"""Fit the HMM, or the mixture without dependence, to the bat steps.

    python fit.py --out fits [--model hmm|mixture] [--coding full|pooled|null]
    python fit.py --out fits --simulated 1      # simulated bats, known parameters

The sampler settings are those of the published mixture (NUTS, 4 chains, 2,000
warmup and 4,000 retained draws each, target acceptance 0.9, seed 123). Writes
``<name>.nc`` with the draws and ``<name>.json`` with the convergence check
(R-hat <= 1.01, bulk and tail ESS >= 400 for every parameter, angles on the
circle, no divergences). A fit that fails the check ends with an error.

Every bat's direction starts within half a radian of its mean heading, and
everything else at random. With random directions too, two of four chains of the
first fit stayed at a direction for bat 7535 that ``direction_modes.py`` shows to
have no weight in the posterior.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--model", choices=("hmm", "mixture"), default="hmm")
parser.add_argument("--coding", choices=("full", "pooled", "null"), default="full")
parser.add_argument("--simulated", type=int, default=None, metavar="SEED",
                    help="fit simulated headings (recovery.simulated_individuals) instead of the data")
parser.add_argument("--warmup", type=int, default=2000)
parser.add_argument("--draws", type=int, default=4000)
parser.add_argument("--chains", type=int, default=4)
parser.add_argument("--target-accept", type=float, default=0.9)
parser.add_argument("--seed", type=int, default=123)
parser.add_argument("--start", choices=("mean", "mode"), default="mean",
                    help="start each bat's direction near the mean of its headings, or near its "
                    "most probable direction in results/direction_modes.csv")

parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")


def fit_name(model, coding="full", simulated=None):
    return f"{model}_{coding}" + ("" if simulated is None else f"_simulated{simulated}")


def starting_values(design, coding, markov, chains, seed, near="mean"):
    """Starting values of every chain before the transforms: uniform within 1 of zero, as
    PyMC's jitter, except each bat's offset in direction, which puts the bat's direction
    within half a radian of the circular mean of its headings, or with ``near="mode"`` of
    its most probable direction (``direction_modes.py``)."""
    import jax
    import numpy as np
    from numpyro.infer.util import initialize_model

    from bat_homing.checks.hmm import model as m
    from bat_homing.checks.hmm.steps import CODINGS

    rng = np.random.default_rng(seed)
    shapes = initialize_model(jax.random.PRNGKey(0), m.model, model_args=(design, coding, markov)).param_info.z
    start = {name: rng.uniform(-1, 1, (chains, *np.shape(z))) for name, z in shapes.items()}
    vector = np.exp(1j * design.y)
    centre = np.angle(np.bincount(design.individual, vector.real) + 1j * np.bincount(design.individual, vector.imag))
    if near == "mode":
        import pandas as pd
        from bat_homing.checks.hmm.steps import RESULTS

        modes = pd.read_csv(RESULTS / "direction_modes.csv", dtype={"tag": str}).set_index("tag")
        centre = np.deg2rad(modes.loc[design.tags, "direction_deg"].to_numpy())
    shared = start["mu0"][:, None]
    if "mu_treat" in start:
        effect = np.concatenate([np.zeros((chains, 1)), start["mu_treat"]], axis=1)
        shared = shared + effect[:, np.asarray(CODINGS[coding])[design.treatment]]
    start["mu_tag"] = np.angle(np.exp(1j * (centre + rng.uniform(-0.5, 0.5, (chains, design.n_individuals)) - shared)))
    return start


def fit(design, coding, markov, *, warmup, draws, chains, target_accept, seed, near="mean"):
    import jax
    from numpyro.infer import MCMC, NUTS

    from bat_homing.checks.hmm import model as m

    mcmc = MCMC(NUTS(m.model, target_accept_prob=target_accept), num_warmup=warmup,
                num_samples=draws, num_chains=chains, chain_method="parallel", progress_bar=False)
    mcmc.run(jax.random.PRNGKey(seed), design, coding, markov,
             init_params=starting_values(design, coding, markov, chains, seed, near),
             extra_fields=("diverging", "num_steps", "accept_prob"))
    return mcmc


def main():
    args = parser.parse_args()
    # one CPU device per chain, set before JAX starts
    os.environ["XLA_FLAGS"] = (os.environ.get("XLA_FLAGS", "")
                               + f" --xla_force_host_platform_device_count={args.chains}")
    os.environ.setdefault("JAX_PLATFORMS", "cpu")
    import arviz as az
    import numpy as np
    from unwrap.diagnostics import check_convergence

    from bat_homing.checks.hmm import model as m
    from bat_homing.checks.hmm import recovery
    from bat_homing.checks.hmm.steps import load_design

    args.out.mkdir(parents=True, exist_ok=True)
    design = load_design(args.data_root)
    if args.simulated is not None:
        design, _ = recovery.simulated_individuals(design, args.simulated)
    name = fit_name(args.model, args.coding, args.simulated)
    begin = time.time()
    mcmc = fit(design, args.coding, args.model == "hmm", warmup=args.warmup, draws=args.draws,
               chains=args.chains, target_accept=args.target_accept, seed=args.seed, near=args.start)
    draws = {k: np.asarray(v) for k, v in mcmc.get_samples(group_by_chain=True).items()}
    seconds = time.time() - begin
    stats = {k: np.asarray(v) for k, v in mcmc.get_extra_fields(group_by_chain=True).items()}
    idata = az.from_dict({"posterior": draws, "sample_stats": stats})
    check = check_convergence(idata, [a for a in m.ANGLES if a in draws], max_rhat=1.01, min_ess=400)
    idata.to_netcdf(args.out / f"{name}.nc")
    report = {**check.as_dict(), "seconds": round(seconds), "leapfrog_steps": float(stats["num_steps"].mean()),
              "warmup": args.warmup, "draws": args.draws, "chains": args.chains,
              "target_accept": args.target_accept, "seed": args.seed, "start": args.start}
    (args.out / f"{name}.json").write_text(json.dumps(report, indent=1) + "\n")
    print(name, check, f"{seconds:.0f} s", sep="\n", flush=True)
    print(check.by_variable().to_string(), flush=True)
    if not check.passed:
        raise SystemExit(f"{name} failed the convergence check")


if __name__ == "__main__":
    main()
