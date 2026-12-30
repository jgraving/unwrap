"""Leave-one-bat-out prediction under the HMM and the mixture.

    python group_loo.py --fits fits --out results

All steps of a bat are predicted together from the other bats. The bat's own
direction, concentration, share and persistence are integrated over their
population distribution in every posterior draw. The integral uses importance
sampling: a bat's likelihood depends only on its four parameters, so it is
computed once at ``--points`` proposed values of them, and each draw reweights
those values by its own population density. Where that leaves fewer than
:data:`MIN_EFFECTIVE` effective values, mostly in draws in which the bats hardly differ
in one parameter, the draw gets proposals of its own. The leave-one-out step is PSIS
(``unwrap.loo.psis_group_loo``).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

os.environ.setdefault("JAX_PLATFORMS", "cpu")

import jax
import jax.numpy as jnp
import numpy as np
import pandas as pd
from jax.scipy.special import logsumexp

from bat_homing.checks.hmm import model as m
from bat_homing.checks.hmm.fit import fit_name
from bat_homing.checks.hmm.saved_draws import open_posterior
from bat_homing.checks.hmm.steps import load_design

#: Proposals: a multivariate t around the bat's posterior, widened, and a share of
#: broad proposals from the population.
T_DF, WIDEN, BROAD = 5.0, 1.4, 0.25
#: Effective number of proposals below which a draw gets its own, and how many of them.
MIN_EFFECTIVE, OWN_POINTS = 200, 10_000


def stacked(path, thin=1):
    """The posterior draws of a fit, chains stacked, and the number of chains."""
    post = open_posterior(path).isel(draw=slice(None, None, thin))
    return {v: post[v].values.reshape(-1, *post[v].shape[2:]) for v in post.data_vars
            if post[v].size < 2e7}, post.sizes["chain"]


@jax.jit
def log_likelihood_at(y, start, points):
    """The log-likelihood of one bat's steps (rows in order, ``start`` at each
    sequence) at every row of ``points``: ``mu``, ``eta_kappa``, ``logit_w`` and, for
    the HMM, ``logit_rho``."""
    mu, kappa = points[:, 0], jax.nn.softplus(points[:, 1])
    w = jax.nn.sigmoid(points[:, 2])
    rho = jax.nn.sigmoid(points[:, 3]) if points.shape[1] == 4 else jnp.zeros_like(w)
    log_norm = m.log_i0(kappa)

    def step(state, now):
        (yes, no, total), (y, start) = state, now
        ratio = jnp.exp(kappa * jnp.cos(y - mu) - log_norm)
        directed = jnp.where(start, w, rho * yes + (1 - rho) * w) * ratio
        undirected = jnp.where(start, 1 - w, rho * no + (1 - rho) * (1 - w))
        density = directed + undirected
        return (directed / density, undirected / density, total + jnp.log(density)), None

    zero = jnp.zeros_like(w)
    (_, _, total), _ = jax.lax.scan(step, (zero, zero, zero), (y, start))
    return total - len(y) * m.LOG_2PI


def log_t(x, centre, chol, df):
    from scipy.special import gammaln

    z = np.linalg.solve(chol, (x - centre).T)
    d = len(centre)
    return (gammaln((df + d) / 2) - gammaln(df / 2) - d / 2 * np.log(df * np.pi)
            - np.log(np.diag(chol)).sum() - (df + d) / 2 * np.log1p((z ** 2).sum(0) / df))


def propose(posterior, population, n, rng):
    """``n`` proposed values of one bat's parameters and their log density.
    ``posterior`` holds the bat's draws and ``population`` draws for a new bat in
    its group, both ``(draws, parameters)`` with the direction first."""
    parts = []
    for draws, share, widen in ((posterior, 1 - BROAD, WIDEN), (population, BROAD, 1.0)):
        direction = np.angle(np.exp(1j * draws[:, 0]).mean())
        x = np.column_stack([np.angle(np.exp(1j * (draws[:, 0] - direction))), draws[:, 1:]])
        centre = np.r_[direction, x[:, 1:].mean(0)]
        chol = np.linalg.cholesky(np.cov(x, rowvar=False) * widen ** 2)
        parts.append((share, centre, chol))
    which = rng.random(n) >= parts[0][0]
    z = rng.standard_normal((n, posterior.shape[1])) / np.sqrt(rng.chisquare(T_DF, n) / T_DF)[:, None]
    x = np.where(which[:, None], parts[1][1] + z @ parts[1][2].T, parts[0][1] + z @ parts[0][2].T)
    x[:, 0] = np.angle(np.exp(1j * x[:, 0]))
    turns = 2 * np.pi * np.arange(-3, 4)  # the direction's density is wrapped around the circle
    unit = np.eye(posterior.shape[1])[0]
    log_q = np.logaddexp.reduce([np.log(share) + log_t(x + t * unit, centre, chol, T_DF)
                                 for share, centre, chol in parts for t in turns])
    return x, log_q


@jax.jit
def population_average(log_ratio, x, mu, mu_kappa, means, sds):
    """The log of the mean over the proposals of likelihood times population density
    over proposal density, in each draw, and the effective number of proposals."""
    def one(args):
        mu, mu_kappa, mean, sd = args
        log_p = (mu_kappa * jnp.cos(x[:, 0] - mu) - m.log_i0(mu_kappa) - m.LOG_2PI
                 + (-0.5 * ((x[:, 1:] - mean) / sd) ** 2 - jnp.log(sd) - 0.5 * m.LOG_2PI).sum(-1))
        lw = log_ratio + log_p
        total = logsumexp(lw)
        return total - jnp.log(len(lw)), jnp.exp(2 * total - logsumexp(2 * lw))

    return jax.lax.map(one, (mu, mu_kappa, means, sds), batch_size=64)


def average_with_own_proposals(y, start, posterior, mean, sd, mu_kappa, rng):
    """The same average for one bat and one draw, with proposals made for that draw: each
    parameter comes from the draw's population distribution (``mean`` and ``sd``, without
    a spread for the direction) if that is narrower than the bat's posterior, and otherwise
    from around the bat's posterior."""
    from scipy.special import logsumexp as sum_exp
    from scipy.stats import t as student

    direction = np.angle(np.exp(1j * posterior[:, 0]).mean())
    centre = np.r_[direction, posterior[:, 1:].mean(0)]
    scale = np.r_[np.angle(np.exp(1j * (posterior[:, 0] - direction))).std(), posterior[:, 1:].std(0)] * WIDEN
    narrow = np.r_[False, sd < scale[1:]]
    centre, scale = np.where(narrow, mean, centre), np.where(narrow, np.r_[1.0, sd], scale)
    z = rng.standard_t(T_DF, (OWN_POINTS, len(centre)))
    x = centre + scale * z
    log_q = (student.logpdf(z, T_DF) - np.log(scale)).sum(1)
    # the direction lies on the circle: turns beyond half a circle are left out
    log_p = np.where(np.abs(x[:, 0] - direction) < np.pi, mu_kappa * np.cos(x[:, 0] - mean[0])
                     - float(m.log_i0(mu_kappa)) - m.LOG_2PI, -np.inf)
    log_p = log_p + (-0.5 * ((x[:, 1:] - mean[1:]) / sd) ** 2 - np.log(sd) - 0.5 * m.LOG_2PI).sum(1)
    lw = np.asarray(log_likelihood_at(y, start, x)) + log_p - log_q
    return sum_exp(lw) - np.log(OWN_POINTS), np.exp(2 * sum_exp(lw) - sum_exp(2 * lw))


def marginal_log_likelihood(draws, design, coding, markov, *, n_points, seed):
    """The log-likelihood of each bat in each draw, its own parameters integrated
    out, ``(draws, bats)``, and the effective number of proposals."""
    rng = np.random.default_rng(seed)
    keys = ("mu", "kappa", "w", "rho")[:4 if markov else 3]
    level = np.asarray(m.CODINGS[coding])[design.treatment]
    individuals = m.individual_parameters(draws, design, coding, markov)
    individuals = np.stack([individuals[k] for k in ("mu", "eta_kappa", "logit_w", "logit_rho")[:len(keys)]], -1)
    mean = np.stack([m.population_predictor(draws, k, coding) for k in keys], -1)  # (S, levels, keys)
    sd = np.stack([draws[m.POPULATION[k][2]] for k in keys[1:]], -1)
    S = len(sd)
    first = np.r_[True, np.diff(design.sequence) != 0]
    out, n_eff = np.empty((S, design.n_individuals)), np.empty((S, design.n_individuals))
    for i in range(design.n_individuals):
        centre = mean[:, level[i]]
        new = np.column_stack([centre[:, 0] + rng.vonmises(0, draws["mu_tag_kappa"]),
                               centre[:, 1:] + sd * rng.standard_normal(sd.shape)])
        x, log_q = propose(individuals[:, i], new, n_points, rng)
        rows = design.individual == i
        ll = np.asarray(log_likelihood_at(design.y[rows], first[rows], x))
        # Proposals whose likelihood is below exp(-40) of the best one are left out of
        # the sum, not of its denominator. Whole blocks, so that few sizes are compiled.
        size = 5000 * int(np.ceil((ll > ll.max() - 40).sum() / 5000))
        keep = np.argsort(-ll)[:size]
        value, eff = population_average((ll - log_q)[keep], x[keep], centre[:, 0],
                                        draws["mu_tag_kappa"], centre[:, 1:], sd)
        out[:, i], n_eff[:, i] = value + np.log(len(keep) / n_points), eff
        for s in np.flatnonzero(n_eff[:, i] < MIN_EFFECTIVE):
            value, eff = average_with_own_proposals(design.y[rows], first[rows], individuals[:, i], centre[s], sd[s],
                                                    draws["mu_tag_kappa"][s], rng)
            if eff > n_eff[s, i]:
                out[s, i], n_eff[s, i] = value, eff
    return out, n_eff


def main():
    from unwrap.loo import elpd_diff_from_pointwise, psis_group_loo

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    parser.add_argument("--models", nargs="+", default=["hmm", "mixture"])
    parser.add_argument("--codings", nargs="+", default=["full", "pooled", "null"])
    parser.add_argument("--thin", type=int, default=4)
    parser.add_argument("--points", type=int, default=40_000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    design = load_design(args.data_root)
    table = pd.DataFrame({"tag": design.tags, "treatment": design.treatment + 1,
                          "steps": np.bincount(design.individual)})
    summary = {}
    for model in args.models:
        for coding in args.codings:
            begin, name = time.time(), fit_name(model, coding)
            draws, chains = stacked(args.fits / f"{name}.nc", args.thin)
            ll, n_eff = marginal_log_likelihood(draws, design, coding, model == "hmm",
                                                n_points=args.points, seed=args.seed)
            loo = psis_group_loo(ll.reshape(chains, -1, design.n_individuals), design.tags)
            table[f"elpd_{name}"], table[f"k_{name}"] = np.asarray(loo.elpd_i), np.asarray(loo.pareto_k)
            summary[name] = {"elpd": float(np.sum(loo.elpd_i)), "max_k": float(np.max(loo.pareto_k)),
                             "individuals_k_above_0.7": int((np.asarray(loo.pareto_k) > 0.7).sum()),
                             "lowest_effective_proposals": float(n_eff.min()),
                             "median_effective_proposals": float(np.median(n_eff)),
                             "seconds": round(time.time() - begin)}
            print(name, json.dumps(summary[name]), flush=True)
    differences = {}
    pairs = [(f"hmm_{c}", f"mixture_{c}") for c in args.codings]
    pairs += [(f"{mod}_{c}", f"{mod}_pooled") for mod in args.models for c in ("full", "null")]
    for a, b in pairs:
        if a in summary and b in summary:
            d, se = elpd_diff_from_pointwise(table[f"elpd_{a}"].to_numpy(), table[f"elpd_{b}"].to_numpy())
            differences[f"{a} - {b}"] = {"difference": float(d), "se": float(se),
                                         "individuals_higher": int((table[f"elpd_{a}"] > table[f"elpd_{b}"]).sum())}
    table.round(4).to_csv(args.out / "group_loo.csv", index=False)
    (args.out / "group_loo.json").write_text(json.dumps({"models": summary, "differences": differences}, indent=1) + "\n")
    print(json.dumps(differences, indent=1))


if __name__ == "__main__":
    main()
