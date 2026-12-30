"""Do the conclusions hold with steps far enough apart to be nearly independent?

The appendix on correlated steps refits the trajectory models to every second
or third step, which are still correlated. This check refits the same models,
with the same priors, sampler settings and seeds, to steps at or near the
distance where the residual autocorrelation reaches its null, and at about half of it,
and repeats each refit from several starting steps.

Answer: the effects behind the main conclusions keep their sign, and their 90% intervals
exclude zero in every converged refit at the wider spacing. Some smaller effects
do not: the effects of density and of density x order on the agreement between locusts, the
direct effect of the approach on the zebras and three of its interactions, and
the effects of the separate bat treatments. The bat mixture converges poorly on
so few steps (9 of 18 refits). The estimates for the zebras vary more between
starting steps than their intervals allow.

Every refit is one job, saved in ``--out`` as a JSON file, so a stopped run
continues where it was. Run it on a compute machine (about four hours on 8 cores). ``--summarize`` writes
the tables in ``results/``: ``wide_spacing_fits.csv`` (sampling checks), ``wide_spacing_effects.csv``
(estimates), ``wide_spacing_decomposition.csv`` (the parts of the zebra approach effect) and
``wide_spacing_scatter.csv`` (:func:`scatter`)::

    python notebooks/correlated_steps/checks/wide_spacing.py --data-root PATH \\
        --out DIR [--study NAME ...] [--shard I/N]
    python notebooks/correlated_steps/checks/wide_spacing.py --out DIR --summarize
"""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from correlated_steps import data, fit, models, posthoc  # noqa: E402
from correlated_steps.models import Refit  # noqa: E402

RESULTS = Path(__file__).parent / "results"
ORDER_DENSITY = "t_density * t_order"

#: ``study -> {every: starting steps}``: the wide spacing, and about half of it.
SPACINGS = {
    "locust_marching": {4: range(4), 7: range(7)},
    "zebra_group_escape": {4: range(4), 8: range(8)},
    "locust_decision": {5: range(5), 9: range(9)},
    "bat_homing": {15: range(0, 15, 5), 30: range(0, 30, 5)},
}
#: The model of each study that the conclusions rest on.
MAIN = {"locust_marching": ORDER_DENSITY, "zebra_group_escape": "+ neighbor alignment",
        "locust_decision": "bimodal", "bat_homing": "vmu"}
#: Starting steps at which the five density--order candidates are also compared.
CANDIDATE_STARTS = {7: (0, 2, 4)}


def jobs(study):
    """``(model, every, start)`` of every refit; ``every=1`` is the study's own fit."""
    out = [(MAIN[study], 1, 0)]
    for every, starts in SPACINGS[study].items():
        out += [(MAIN[study], every, start) for start in starts]
    if study == "locust_marching":
        out += [("candidates", every, start) for every, starts in CANDIDATE_STARTS.items()
                for start in starts]
    if study == "locust_decision":
        out += [("unimodal", every, start) for every, starts in SPACINGS[study].items()
                for start in starts]
    if study == "bat_homing":
        out += [("pooled", every, start) for every, starts in SPACINGS[study].items()
                for start in starts]
        out.append(("pooled", 1, 0))
    return out


def summary(draws, kind="kappa"):
    mean, lo, hi, sd = posthoc.summarize_draws(np.asarray(draws).reshape(-1), kind)
    return {"mean": mean, "lo": lo, "hi": hi, "sd": sd}


def bat_quantities(idata):
    """Each treatment (or covered eyes, in the pooled model) minus control,
    for a bat with its own offsets at zero."""
    from scipy.special import expit
    from unwrap.link.numpy import softplus
    from unwrap.vonmises import sector_probability

    post = idata.posterior
    flat = {v: np.asarray(post[v]).reshape(-1, *post[v].shape[2:]) for v in
            ("mu0", "mu_treat", "eta_kappa0", "kappa_treat", "logit_p0", "beta_treat")}

    def by_treatment(base, effect):
        return flat[base][:, None] + np.column_stack([np.zeros(len(flat[base])), flat[effect]])

    mu = by_treatment("mu0", "mu_treat")
    kappa = softplus(by_treatment("eta_kappa0", "kappa_treat"))
    w = expit(by_treatment("logit_p0", "beta_treat"))
    labels = (("covered eyes",) if mu.shape[1] == 2 else posthoc.BAT_LABELS)
    directed = sector_probability(mu, kappa, np.pi / 6)
    everything = w * directed + (1 - w) / 6
    out = {}
    for name, x in (("concentration", kappa), ("mixture weight", w),
                    ("directed heading within 30 deg", directed),
                    ("any heading within 30 deg", everything)):
        for t, label in enumerate(labels, start=1):
            out[f"{name}: {label}"] = summary(x[:, t] - x[:, 0])
    for t, label in enumerate(labels, start=1):
        out[f"mean direction (deg): {label}"] = summary(np.rad2deg(flat["mu_treat"][:, t - 1]), "mu")
    for v in ("sigma_kappa_tag", "sigma_p_tag", "mu_tag_kappa"):
        out[v] = summary(post[v])
    return out


def locust_order_quantities(idata, df):
    from locust_marching import order_density_effects

    out = {f"{name}": summary(x, kind)
           for (name, kind), x in posthoc.effects("locust_marching", idata).items()}
    table = order_density_effects.order_effects(idata, df)
    return out, table.to_dict("records")


def locust_mixture_quantities(idata):
    out = {name: summary(x, kind)
           for (name, kind), x in posthoc.effects("locust_decision", idata).items()}
    mu = np.asarray(idata.posterior["mu_pop_sorted"]).reshape(-1, 2)
    out["angle between the two directions (deg)"] = summary(
        np.rad2deg(np.abs(np.angle(np.exp(1j * (mu[:, 1] - mu[:, 0]))))))
    out["weight of component 2"] = summary(
        np.asarray(idata.posterior["weights_pop_sorted"])[..., 1])
    return out


def zebra_quantities(idata, df):
    from zebra_group_escape import posthoc as zebra_posthoc

    out = {name: summary(x, kind)
           for (name, kind), x in posthoc.effects("zebra_group_escape", idata).items()}
    split = zebra_posthoc.approach_decomposition(idata, df)
    return out, split["contrib"].to_dict("records")


def prior_sds(model):
    """Prior SD of every scalar or treatment-level parameter, from 4,000 prior draws."""
    import pymc as pm

    pm_model = model.backend.model if hasattr(model, "backend") else model
    names = [v.name for v in pm_model.free_RVs]
    with pm_model:
        prior = pm.sample_prior_predictive(4000, var_names=names, random_seed=1).prior
    out = {}
    for name in names:
        x = np.asarray(prior[name]).reshape(4000, -1)
        if x.shape[1] <= 4:
            out[name] = [float(s) for s in x.std(0)]
    return out


def posterior_sds(idata, names):
    out = {}
    for name in names:
        if name in idata.posterior:
            x = np.asarray(idata.posterior[name])
            out[name] = [float(s) for s in x.reshape(x.shape[0] * x.shape[1], -1).std(0)]
    return out


def sample(study, label, every, df):
    """The model of one job and its fit."""
    if every == 1 and label == MAIN[study]:
        return fit.load_full(study, df)
    if label == "unimodal":
        from locust_decision import models as ld_models

        model = ld_models.build_unimodal(df)
    elif label == "pooled":
        from bat_homing import models as bat_models

        model = bat_models.vmu_model(df, treatments="pooled")
    else:
        model = models.build(Refit(study, label, every), df)
        if study == "zebra_group_escape":
            model.build()
    return model, fit.sample_model(Refit(study, label, every), model)


def step_elpd(model, idata):
    """Log predictive density of every step by PSIS-LOO, and the largest Pareto k."""
    import pymc as pm
    from unwrap.loo import loo_pointwise

    if getattr(idata, "log_likelihood", None) is None:
        idata = pm.compute_log_likelihood(idata, model=model, progressbar=False)
    elpd, k = loo_pointwise(idata)[:2]
    return [float(x) for x in np.asarray(elpd)], float(np.max(np.asarray(k)))


def run(study, label, every, start, full):
    df = data.thin(full, every, start)
    if study == "locust_decision":
        # The models number the locusts from 0 without gaps, but a later starting
        # step leaves out locusts with few steps.
        df["animal_id"] = pd.factorize(df["animal_id"], sort=True)[0]
    n = df.groupby("animal").size()
    row = {"study": study, "model": label, "every": every, "start": start, "steps": len(df),
           "animals": len(n), "median_steps": float(n.median()), "min_steps": int(n.min())}
    if label == "candidates":
        fits = {}
        for name, rhs in zip(("No predictors", "Density", "Order", "Density + Order",
                              "Density × Order"), models.DENSITY_ORDER_CANDIDATES):
            fits[name] = sample(study, rhs, every, df)[1]
        from locust_marching import models as la_models

        fits = dict(zip([label for label, _ in la_models.MODELS], fits.values()))
        row["ranking"] = posthoc.group_loo_ranking(fits, df).to_dict("records")
        row["sampling"] = {k: posthoc.sampling_summary(v) for k, v in fits.items()}
        return row
    model, idata = sample(study, label, every, df)
    row["sampling"] = posthoc.sampling_summary(idata)
    row["prior_sd"] = prior_sds(model)
    row["posterior_sd"] = posterior_sds(idata, row["prior_sd"])
    if study == "locust_marching":
        row["quantities"], row["order_effects"] = locust_order_quantities(idata, df)
    elif study == "zebra_group_escape":
        row["quantities"], row["decomposition"] = zebra_quantities(idata, df)
    elif study == "bat_homing":
        row["quantities"] = bat_quantities(idata)
    else:
        if label == "bimodal":
            row["quantities"] = locust_mixture_quantities(idata)
        row["elpd_i"], row["max_pareto_k"] = step_elpd(model, idata)
        row["animal"] = [int(a) for a in df["animal_id"]]
    return row


def load_rows(folder):
    return [json.loads(p.read_text()) for p in sorted(Path(folder).glob("*.json"))]


def summarize(rows):
    """The tables of the finished jobs: the sampling checks (one row per fit), the
    estimates (one row per fit and quantity) and the parts of the zebra approach effect."""
    fits, quantities, parts = [], [], []
    for r in rows:
        key = {k: r[k] for k in ("study", "model", "every", "start")}
        if r["model"] == "candidates":
            fits += [{**key, "model": name, "steps": r["steps"], "animals": r["animals"], **s}
                     for name, s in r["sampling"].items()]
            continue
        fits.append({**key, **{k: r[k] for k in ("steps", "animals", "median_steps", "min_steps")},
                     **r["sampling"]})
        for name, q in r.get("quantities", {}).items():
            quantities.append({**key, "quantity": name, **q})
        parts += [{"study": r["study"], "every": r["every"], "start": r["start"], **part}
                  for part in r.get("decomposition", [])]
    return pd.DataFrame(fits), pd.DataFrame(quantities), pd.DataFrame(parts)


def scatter(fits, quantities):
    """How much the estimates vary between starting steps, for the converged refits and,
    where some did not converge, for all of them.

    ``scatter_ratio`` is the SD of the posterior means over the starting steps divided by the
    mean posterior SD. It is about 1 for independent refits whose intervals are right, and lower
    here because the refits share their animals. ``sd_vs_full`` is the mean posterior SD divided
    by that of the fit to all steps."""
    key = ["study", "model", "every", "start"]
    passed = ((fits["divergences"] == 0) & (fits["max_rhat"] <= 1.01)
              & (fits["min_ess_bulk"] >= 400) & (fits["min_ess_tail"] >= 400))
    table = quantities.merge(fits[key].assign(passed=passed), on=key, how="left")
    rows = []
    for (study, model, quantity), q in table.groupby(["study", "model", "quantity"], sort=False):
        full = q.loc[q["every"] == 1, "sd"].iloc[0]
        for every, refits in q[q["every"] > 1].groupby("every"):
            groups = {"passing": refits[refits["passed"]]}
            if not refits["passed"].all():
                groups["all"] = refits
            for name, g in groups.items():
                between, within = g["mean"].std(), g["sd"].mean()
                rows.append({"study": study, "model": model, "quantity": quantity, "every": every,
                             "fits": name, "n": len(g), "sd_means": between, "mean_post_sd": within,
                             "scatter_ratio": between / within, "sd_vs_full": within / full,
                             "sqrt_every": np.sqrt(every)})
    return pd.DataFrame(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout")
    parser.add_argument("--out", type=Path, required=True, help="folder of the JSON files")
    parser.add_argument("--study", nargs="+", choices=tuple(SPACINGS), default=list(SPACINGS))
    parser.add_argument("--shard", default="0/1", help="run every N-th job, starting at I (I/N)")
    parser.add_argument("--limit", type=int, help="stop after this many jobs")
    parser.add_argument("--summarize", action="store_true",
                        help="write the tables in results/ from the finished jobs")
    args = parser.parse_args(argv)
    if args.summarize:
        fits, quantities, parts = (t.round(4) for t in summarize(load_rows(args.out)))
        RESULTS.mkdir(exist_ok=True)
        for name, table in (("fits", fits), ("effects", quantities), ("decomposition", parts),
                            ("scatter", scatter(fits, quantities).round(3))):
            table.to_csv(RESULTS / f"wide_spacing_{name}.csv", index=False)
        return 0
    args.out.mkdir(parents=True, exist_ok=True)
    shard, n_shards = map(int, args.shard.split("/"))
    todo = [(study, *job) for study in args.study for job in jobs(study)]
    full, done = {}, 0
    for i, (study, label, every, start) in enumerate(todo):
        if i % n_shards != shard:
            continue
        name = "".join(c if c.isalnum() else "_" for c in label)
        path = args.out / f"{study}-{name}-every{every}-start{start}.json"
        if path.exists():
            continue
        if study not in full:
            full[study] = data.load_steps(study, data_root=args.data_root)
        t0 = time.time()
        try:
            row = run(study, label, every, start, full[study])
        except Exception as error:  # noqa: BLE001  (one failed job must not stop the others)
            print(f"FAILED {path.stem}: {type(error).__name__}: {error}", flush=True)
            continue
        row["seconds"] = round(time.time() - t0)
        path.write_text(json.dumps(row, default=float))
        print(f"{path.stem}: {row['steps']} steps, {row['seconds']} s, {row['sampling']}", flush=True)
        done += 1
        if args.limit and done >= args.limit:
            break
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
