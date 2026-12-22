"""Fit, or load, the models of the locust marching study.

The notebook, this script and ``figures.py`` share one definition of the
fits: the seed and sampler settings, the fit-cache names and metadata, and
the pinned snapshots in ``jgraving/unwrap-data`` (:data:`PIN_REVISION`,
:data:`PIN_SHA256`). Five kinds of fit:

* the first look (``locust_density_mean_direction``), density x order on one
  mean direction per animal;
* the five candidates (:func:`fit_candidates`,
  ``locust_density_hier_<terms>``), sampled with nutpie and checked against
  the hard gates of ``posthoc``;
* the final fit (:func:`load_or_fit_final`, ``locust_density_hier``): the
  density x order candidate, sampled the same way and saved with Bambi's
  uncentred intercepts;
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

#: unwrap-data commit holding the snapshots the paper's numbers come from,
#: and the SHA-256 of each file.
PIN_REVISION = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
PIN_SHA256 = {
    "fit_cache/locust_density_hier.meta.json":
        "e262db02063dca72bad1132b03d79178e055dc0d0d4ca2954d69be91beacc94e",
    "fit_cache/locust_density_hier.nc":
        "2929e5a26be90fcd2ff25d9d4d78ec4a28b27ab8213d60a291609daf58efeab6",
    "fit_cache/locust_density_hier_intercept.meta.json":
        "353873011ad36b8de30ecfc3ab704ebae1983a07add99b25fadbdb204bed4bbe",
    "fit_cache/locust_density_hier_intercept.nc":
        "5e7c00f451c176c54beeaf2fd7cc9771449517192db2c9cc0d14b9d4443697b5",
    "fit_cache/locust_density_hier_t_density.meta.json":
        "172738b24088ac9e830da849e7259d97350b9e749e297848441862f440ddcb9a",
    "fit_cache/locust_density_hier_t_density.nc":
        "1c35152868679e7ecdd2f3b519d546fcba0bd53f9e64deb8ce5836f705e65601",
    "fit_cache/locust_density_hier_t_densitypt_order.meta.json":
        "802cc9efea27265d04cb70d01bdb52aa4af92186c534421c0e80808218fb53be",
    "fit_cache/locust_density_hier_t_densitypt_order.nc":
        "1573aea548b56e0d4c44cd68a7ed0b5e90c892927716741cb4301b2a32d6155f",
    "fit_cache/locust_density_hier_t_densityxt_order.meta.json":
        "4659c42fa90c8b5de518d720f85e49e0e664c5a7c974633dc917c405dc7455b1",
    "fit_cache/locust_density_hier_t_densityxt_order.nc":
        "cae1ed1eadd7dbf80909fce0c0de5559da948245b7004a04812dc46457d1560e",
    "fit_cache/locust_density_hier_t_order.meta.json":
        "2333763b466fbbac16abcf40cc72f35fcef5496237a035e72ace840f8cae2534",
    "fit_cache/locust_density_hier_t_order.nc":
        "7afdb35d23b1357b20d93acfd19ff86f5f2c56bb8e17abdc36171b5bee20cb77",
}
#: The tables the pinned fits were sampled on are built from the
#: ``density_order/`` parts at :data:`PIN_REVISION` with this study's
#: preprocessing. The headings come from ``arctan2`` on interpolated
#: positions, so their last bits, and with them an exact
#: :func:`~unwrap.fit_cache.data_fingerprint`, vary between CPUs and NumPy
#: builds (the same table hashes to ``80445e42`` in one environment and
#: ``f7f26915`` on an older Xeon). A table whose fingerprint differs from the
#: pinned one is compared row by row with the stored rows of the pinned
#: table (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`).
#:
#: Fingerprints of the tables of the pinned fits whose metadata records none
#: (the others are read from their ``.meta.json``): the final fit's
#: ``df[["animal_id", "y", "t_density", "t_order"]]`` (23,740 rows, the same
#: table as the five candidates).
HIER_DATA_SHA256 = "80445e426be0b151fe06bf798b7cd77bdf2f2a1e82a4c92ff59cb2d0b17c3aa1"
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
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / f"locust-marching-{pinned.FITS_REVISION[:8]}"

#: Final fit: the density x order candidate, with the same sampler and seed
#: (:func:`sample_final`), so its draws are the candidate's.
FINAL = "locust_density_hier"


def final_meta(seed=SEED):
    return {"model": FINAL, "seed": int(seed), "sampler": "nutpie", **SAMPLER,
            "kappa_priors": models.KAPPA_PRIORS, "intercepts": "uncentred"}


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
    name = candidate_name(rhs).replace(FINAL, OWN_DIRECTION)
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


def candidate_name(rhs):
    """Fit-cache name of the candidate with right-hand side ``rhs``."""
    tag = rhs.replace(" ", "").replace("*", "x").replace("+", "p") or "intercept"
    return f"{FINAL}_{tag}"


#: Fingerprint of each pinned fit's input table (see :data:`HIER_DATA_SHA256`).
PIN_DATA_SHA256 = {
    FINAL: HIER_DATA_SHA256,
    MEAN_DIRECTION: HIER_DATA_SHA256,
    INDIVIDUAL_DIRECTION: HIER_DATA_SHA256,
    INDIVIDUAL_DIRECTION_BY_ORDER: HIER_DATA_SHA256,
    **{own_direction_name(rhs, integrate): HIER_DATA_SHA256
       for _, rhs in models.MODELS for integrate in (False, True)},
    **{candidate_name(rhs): HIER_DATA_SHA256 for _, rhs in models.MODELS},
}


def candidate_meta(rhs, seed=SEED):
    return {"model": f"{FINAL} ({rhs or '1'})", "seed": int(seed),
            "sampler": "nutpie", **SAMPLER, "kappa_priors": models.KAPPA_PRIORS}


#: Sampler settings of the candidate fits: nutpie with a low-rank mass
#: matrix and 2000 tuning steps. With 1000 tuning steps (seed 123) the
#: order-only model failed the gates on kappa_Intercept (R-hat 1.025, bulk
#: ESS 347, 0 divergences), and centred random intercepts were worse
#: (R-hat 1.032, bulk ESS 214). With 2000 tuning steps it passes (max R-hat
#: 1.006, min bulk ESS 1404, min tail ESS 579, 0 divergences).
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


def sample_final(model, seed=SEED, cores=4):
    """Sample the final ``model`` as the candidates are sampled, with the
    intercepts on Bambi's uncentred scale (:func:`uncentre_intercepts`)."""
    return uncentre_intercepts(model, fit_hierarchical(model, seed=seed, cores=cores))


def _pinned_root() -> Path:
    """An unwrap-data checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    return pinned.find_root(PIN_SHA256, PIN_REVISION, PIN_CACHE)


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
                f"was sampled on ({exc}). Restore unwrap-data "
                f"{PIN_REVISION[:8]}, or refit with UNWRAP_PY_FIT_CACHE=1.") from None
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    pinned.fetch(root, files, PIN_REVISION, download=True)
    obj = fit_cache.load_snapshot(name, expect=meta, directory=root / "fit_cache")
    print(f"Pinned fit: {label or name} <- unwrap-data {PIN_REVISION[:8]}")
    return obj


def load_or_fit(name, fit_fn, *, meta, data=None, label=None):
    """The pinned snapshot by default, or the development fit cache (which
    may call ``fit_fn`` and save the result) with ``UNWRAP_PY_FIT_CACHE=1``."""
    if not fit_cache.enabled():
        return load_pinned(name, meta=meta, data=data, label=label)
    return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data, label=label)


def load_or_fit_final(model, seed=SEED, fit_fn=None):
    """The final fit of ``model`` (``models.hierarchical_model(df,
    "t_density * t_order")``).

    ``model`` may be built outside this module (the notebook writes the
    final model out); it is checked against
    :func:`models.hierarchical_model` (formula, family, links and priors, as
    Bambi prints them), so the pinned fit belongs to it, and a difference
    raises ``ValueError``. ``fit_fn`` samples it (default:
    :func:`sample_final`); it is only called with ``UNWRAP_PY_FIT_CACHE=1``
    and no valid snapshot."""
    reference = models.hierarchical_model(model.data, "t_density * t_order")
    if model.backend is None:
        model.build()
    if str(model) != str(reference):
        raise ValueError(
            "The model differs from models.hierarchical_model(df, 't_density * t_order'), "
            f"which the pinned fit {FINAL} was sampled from:\n{model}\n-- expected --\n{reference}")
    if fit_fn is None:
        def fit_fn():
            return sample_final(model, seed=seed)
    return load_or_fit(
        FINAL, fit_fn,
        meta=final_meta(seed), data=model.data[FIT_COLUMNS],
        label=f"density hierarchical fit ({FINAL})")


def load_or_fit_mean_direction(model, df, seed=SEED):
    """The fit of ``models.mean_direction_model(posthoc.mean_direction_table(df))``;
    ``df`` is the step table that the directions come from."""
    return load_or_fit(MEAN_DIRECTION, lambda: sample_final(model, seed=seed),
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
    ``predict`` (and :func:`loio`) expect that. This does the same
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


def fit_candidates(df, seed=SEED):
    """Fit the five candidates and check each against ``GATES``.

    Each fit comes from :func:`load_or_fit` (the pinned snapshot by
    default). Raises if a fit fails a gate, after printing its numbers. Returns ``(fits, gates)``:
    ``fits`` maps a name to ``(model, idata)``, ``gates`` is a DataFrame."""
    fits, rows = {}, []
    for name, rhs in models.MODELS:
        model = models.hierarchical_model(df, rhs)
        idata = load_or_fit(
            candidate_name(rhs), lambda model=model: fit_hierarchical(model, seed=seed),
            meta=candidate_meta(rhs, seed),
            data=df[FIT_COLUMNS],
            label=f"hierarchical fit {name}")
        # The fit and its cached snapshot both hold the graph's centred
        # intercepts; convert them once, after the cache.
        idata = uncentre_intercepts(model, idata)
        g = posthoc.sampling_gates(idata)
        rows.append({"model": name, **g})
        print(f"{name}: R-hat {g['max_rhat']:.4f}, bulk ESS {g['min_ess_bulk']:.0f}, "
              f"tail ESS {g['min_ess_tail']:.0f}, divergences {g['divergences']}")
        if not g["passed"]:
            raise RuntimeError(f"{name} failed the sampling gates: {g}")
        fits[name] = (model, idata)
    return fits, pd.DataFrame(rows)


def load_steps(data_root=None, step_length=None):
    """The notebook's step-level modelling table ``df`` (raw tracks,
    rediscretized, then ``posthoc.fit_table``), at 6 body lengths unless
    ``step_length`` (in the trajectories' units) is given."""
    kw = {} if step_length is None else {"step_length": float(step_length)}
    return posthoc.fit_table(data.rediscretize_locust_marching(
        load_locust_marching(data_root=data_root), **kw))


#: What ``--only`` selects.
KINDS = ("mean-direction", "candidates", "final", "individual-direction",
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
    if "candidates" in args.only:
        plan += [(candidate_name(rhs), models.hierarchical_model(df, rhs), candidate_meta(rhs))
                 for _, rhs in models.MODELS]
    if "final" in args.only:
        plan.append((FINAL, models.hierarchical_model(df, "t_density * t_order"), final_meta()))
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
    if "candidates" in args.only:
        fit_candidates(df)
    if "final" in args.only:
        load_or_fit_final(built[FINAL])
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
