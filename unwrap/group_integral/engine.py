"""Group-marginal log-likelihood for general group effects.

:func:`marginal_log_likelihood` integrates a list of :class:`GroupEffect` out
of each group's likelihood, for every posterior draw. It prepares the data
once (groups padded to a common length), then runs fixed-size batches of
(draw, group) pairs through one compiled function per stage:

1. find the mode of each pair's log integrand (scan, then Newton) in double
   precision;
2. integrate around it: the nested rule for up to 3 coordinates, defensive
   quasi-Monte Carlo importance sampling above that (with a two-set
   convergence diagnostic).

With ``float32=True`` stage 2 runs in single precision (several times
faster on consumer GPUs), and any pair that comes out non-finite is redone
in double precision.
"""
from __future__ import annotations

from contextlib import nullcontext
import math
import time
import warnings

import numpy as np

from . import rules
from .backend import get_backend
from .likelihood import check_structure, log_integrand, structure_from_effects
from .normal_direction import WIDEST

#: Rule above which the nested rule is replaced by importance sampling.
MAX_NESTED_DIMS = 3


def choose_rule(st, rule=None):
    """``"none"``, ``"nested"`` or ``"qmc"`` for the structure ``st``."""
    D = st.n_effects
    if D == 0:
        return "none"
    if rule in ("nested", "qmc"):
        if rule == "nested" and (len(st.outer) > 2 or len(st.inner) > 2):
            raise ValueError("the nested rule takes at most 2 direction and 2 other effects")
        return rule
    if rule is not None:
        raise ValueError(f"unknown rule {rule!r} for general group effects")
    if D <= MAX_NESTED_DIMS and len(st.outer) <= 2 and len(st.inner) <= 2:
        return "nested"
    return "qmc"


def double_precision(backend):
    """Context in which JAX computes in float64 (nothing to do for NumPy)."""
    if backend != "jax":
        return nullcontext()
    import jax

    enable = getattr(jax, "enable_x64", None)
    if enable is None:
        from jax.experimental import enable_x64 as enable
    return enable(True)


def pad_groups(group):
    """Sorted labels, (G, Nmax) observation indices and mask."""
    labels, codes = np.unique(np.asarray(group).reshape(-1), return_inverse=True)
    order = np.argsort(codes, kind="stable")
    counts = np.bincount(codes, minlength=labels.size)
    G, Nmax = labels.size, int(counts.max())
    idx = np.zeros((G, Nmax), int)
    mask = np.zeros((G, Nmax), bool)
    starts = np.r_[0, np.cumsum(counts)[:-1]]
    for g in range(G):
        idx[g, :counts[g]] = order[starts[g]:starts[g] + counts[g]]
        mask[g, :counts[g]] = True
    return labels, idx, mask


class GroupProblem:
    """The data of every group and draw, ready to be taken in batches of
    (draw, group) pairs.

    Groups are padded to a common length. A predictor that is constant within
    every group is stored once per group, (S, G, K), instead of per
    observation, (S, n, K).
    """

    def __init__(self, y, group, mu, eta, logit, effects, scales, cholesky, *, uniform,
                 kappa_link):
        self.n_draws, _, n_components = mu.shape
        # A Normal direction intercept wider than WIDEST is uniform on the circle.
        on_direction = [i for i, e in enumerate(effects)
                        if e.target == "mu" and e.x is None and not e.circular]
        scales = {**scales, **{i: np.minimum(scales[i], WIDEST) for i in on_direction}}
        self.structure = structure_from_effects(
            effects, n_components, uniform, logit is not None, kappa_link,
            independent=cholesky is None,
            widest=max((float(np.max(scales[i])) for i in on_direction), default=0.0))
        problem = check_structure(self.structure)
        if problem:
            raise ValueError(problem)
        self.labels, self.idx, self.mask = pad_groups(group)
        self.y = np.asarray(y, float)
        self.covariates = [None if e.x is None else np.asarray(e.x, float).reshape(-1)
                           for e in effects]
        self.predictors, self.by_group = {}, {}
        for name, a in (("mu", mu), ("eta", eta), ("logit", logit)):
            if a is not None:
                per_group = self.one_per_group(a)
                self.by_group[name] = per_group is not None
                self.predictors[name] = a if per_group is None else per_group
        circular = self.structure.circular_index
        self.kappa_b = (np.stack([scales[i] for i in circular], axis=1) if circular
                        else np.zeros((self.n_draws, 0)))
        self.cholesky = self.cholesky_factor(scales, cholesky)

    def one_per_group(self, a):
        """(S, G, K) when ``a`` (S, n, K) is constant within every group, else None."""
        g = a[:, self.idx[:, 0], :]
        full = g[:, np.repeat(np.arange(self.labels.size), self.mask.sum(1)), :]
        observed = a[:, self.idx[self.mask], :]
        return g if np.allclose(observed, full, rtol=1e-12, atol=1e-12) else None

    def cholesky_factor(self, scales, cholesky):
        """(S, En, En) Cholesky factor of the Normal effects: the one given, or
        a diagonal of their SDs."""
        normal = self.structure.normal_index
        shape = (self.n_draws, len(normal), len(normal))
        if cholesky is not None:
            return np.asarray(cholesky, float).reshape(shape)
        L = np.zeros(shape)
        for a, i in enumerate(normal):
            L[:, a, a] = scales[i]
        return L

    def arrays(self, B):
        """Every array on the backend ``B``."""
        return {"y": B.asarray(self.y), "kb": B.asarray(self.kappa_b),
                "L": B.asarray(self.cholesky),
                "X": tuple(None if x is None else B.asarray(x) for x in self.covariates),
                "idx": B.xp.asarray(self.idx), "mask": B.xp.asarray(self.mask),
                **{name: B.asarray(a) for name, a in self.predictors.items()}}

    def log_integrand(self, B, arrays, s, g):
        """The log integrand of the pairs of draws ``s`` and groups ``g``, as a
        function of ``theta``."""
        ii = arrays["idx"][g]                                    # (P, Nmax)
        data = {"y": arrays["y"][ii], "mask": arrays["mask"][g],
                "X": tuple(None if x is None else x[ii] for x in arrays["X"]),
                "kb": arrays["kb"][s], "L": arrays["L"][s]}
        for name, by_group in self.by_group.items():
            a = arrays[name]
            data[name] = (a[s, g][:, None, :] if by_group        # (P, 1, K)
                          else a[s[:, None], ii])                # (P, N, K)
        return lambda theta: log_integrand(B, self.structure, data, theta)


def mode_stage(problem, B, B_scan, scan_arrays, *, n_newton, n_polish, seed):
    """Compiled function ``(arrays, s, g) -> (theta, max |gradient|, lam, V)``:
    the mode of each pair and the curvature there, in the precision of ``B``.

    With a second, single-precision backend ``B_scan``, the scan and Newton's
    method run there and only ``n_polish`` Newton steps in ``B``: double
    precision is slow on consumer GPUs, and this keeps the mode exact.
    """
    E = problem.structure.n_effects
    if E:
        grid = rules.split_into_blocks(
            rules.scan_grid(problem.structure.circular, seed=seed), 256, 0.0)

    def find(B, arrays, s, g, n_iter, theta0=None):
        xp, P = B.xp, s.shape[0]
        if E == 0:
            return xp.zeros((P, 0)), xp.zeros((P,)), xp.ones((P, 0)), xp.zeros((P, 0, 0))
        h = problem.log_integrand(B, arrays, s, g)
        theta, grad, lam, V = rules.find_mode(
            B, h, B.asarray(grid), P, E, n_newton=n_iter,
            theta0=None if theta0 is None else B.asarray(theta0))
        return theta, xp.max(xp.abs(grad), axis=-1), lam, V

    if B_scan is B:
        return B.jit(lambda arrays, s, g: find(B, arrays, s, g, n_newton))
    scan = B_scan.jit(lambda arrays, s, g: find(B_scan, arrays, s, g, n_newton)[0])
    polish = B.jit(lambda arrays, s, g, theta0: find(B, arrays, s, g, n_polish, theta0))
    return lambda arrays, s, g: polish(arrays, s, g, scan(scan_arrays, s, g))


def node_stage(problem, B, which, *, n_t, reach, n_b, n_circle, n_qmc, node_block, seed):
    """Compiled function ``(arrays, s, g, theta, lam, V) -> (value, difference)``:
    the log integral of each pair around its mode by the rule ``which``, and
    the difference between the two quasi-Monte Carlo point sets (0 for the
    other rules)."""
    st = problem.structure
    if which == "qmc":
        qmc_sets = [rules.qmc_points(st.n_effects, st.circular, n_qmc, 3.0, seed + 11 * r)
                    for r in (1, 2)]

    def integrate(arrays, s, g, theta, lam, V):
        h = problem.log_integrand(B, arrays, s, g)
        theta, lam, V = (B.asarray(a) for a in (theta, lam, V))
        if which == "qmc":
            a, b = (rules.importance_qmc(B, h, theta, lam, V, st.circular, t, p,
                                         node_block=node_block) for t, p in qmc_sets)
            return B.xp.logaddexp(a, b) - math.log(2.0), B.xp.abs(a - b)
        if which == "nested":
            v = rules.nested(B, h, theta, lam, V, st.outer, st.inner, n_t=n_t, reach=reach,
                             n_b=n_b, n_circle=n_circle, circular=st.circular,
                             node_block=node_block)
        else:
            v = h(theta)
        return v, B.xp.zeros_like(v)

    return B.jit(integrate)


def pair_batches(n_draws, n_groups, size):
    """``(slice, draws, groups)`` of every batch of (draw, group) pairs. The
    last batch repeats its last pair up to ``size``, so all compile once."""
    n_pairs = n_draws * n_groups
    for start in range(0, n_pairs, size):
        stop = min(n_pairs, start + size)
        pairs = np.minimum(np.arange(start, start + size), stop - 1)
        yield slice(start, stop), pairs // n_groups, pairs % n_groups


def marginal_log_likelihood(y, group, mu, eta, logit, effects, scales, cholesky, *,
                            uniform, kappa_link="softplus", backend="jax", float32=False,
                            rule=None, n_t=61, reach=7.0, n_b=9, n_circle=25, n_qmc=2048,
                            qmc_tol=1e-2, pair_batch=128, node_block=256, n_newton=30,
                            n_polish=1, seed=0):
    """(S, G) log-likelihood of each group with its effects integrated out.

    ``mu``, ``eta``, ``logit``: (S, n, K) arrays (``logit`` may be None).
    ``scales``: per effect, the (S,) population SD (Normal) or concentration
    (von Mises). ``cholesky``: (S, En, En) Cholesky factor of the Normal
    effects' covariance, or None for independent effects with SD ``scales``.
    Returns ``(ll, labels, info)``; ``info`` reports the rule, the largest
    gradient at the mode, the QMC two-set difference and float64 retries.
    """
    problem = GroupProblem(y, group, mu, eta, logit, effects, scales, cholesky, uniform=uniform,
                           kappa_link=kappa_link)
    n_effects = problem.structure.n_effects
    which = choose_rule(problem.structure, rule)
    if which == "qmc":
        warnings.warn(f"{n_effects} group effects: integrating by quasi-Monte Carlo "
                      "importance sampling; check info['qmc_max_diff']", stacklevel=3)

    S, G = problem.n_draws, problem.labels.size
    ll, max_grad, qmc_diff = np.empty(S * G), np.empty(S * G), np.zeros(S * G)
    retries, seconds_mode, seconds_nodes = 0, 0.0, 0.0
    node_options = dict(n_t=n_t, reach=reach, n_b=n_b, n_circle=n_circle, n_qmc=n_qmc,
                        node_block=node_block, seed=seed)
    with double_precision(backend):
        B64 = get_backend(backend, "float64")
        B_nodes = get_backend(backend, "float32") if float32 else B64
        arrays64 = problem.arrays(B64)
        arrays = problem.arrays(B_nodes) if float32 else arrays64
        find_modes = mode_stage(problem, B64, B_nodes, arrays, n_newton=n_newton,
                                n_polish=n_polish, seed=seed)
        integrate = node_stage(problem, B_nodes, which, **node_options)
        integrate64 = node_stage(problem, B64, which, **node_options) if float32 else integrate

        for batch, draws, groups in pair_batches(S, G, pair_batch):
            size = batch.stop - batch.start
            s, g = B64.xp.asarray(draws), B64.xp.asarray(groups)
            t0 = time.perf_counter()
            theta, grad, lam, V = find_modes(arrays64, s, g)
            max_grad[batch] = np.asarray(grad, float)[:size]
            t1 = time.perf_counter()
            v, diff = (np.asarray(a, float) for a in integrate(arrays, s, g, theta, lam, V))
            seconds_mode += t1 - t0
            seconds_nodes += time.perf_counter() - t1
            bad = ~np.isfinite(v)
            if float32 and bad[:size].any():
                retries += int(bad[:size].sum())
                v64, diff64 = (np.asarray(a, float)
                               for a in integrate64(arrays64, s, g, theta, lam, V))
                v = np.where(bad, v64, v)
                diff = np.where(np.isfinite(v64), diff, diff64)
            ll[batch], qmc_diff[batch] = v[:size], diff[:size]

    info = {"rule": which, "n_effects": n_effects,
            "max_grad_at_mode": float(max_grad.max()) if ll.size else 0.0,
            "float64_retries": retries, "seconds_mode": round(seconds_mode, 2),
            "seconds_nodes": round(seconds_nodes, 2)}
    if which == "qmc":
        info["qmc_max_diff"] = float(qmc_diff.max())
        if info["qmc_max_diff"] > qmc_tol:
            warnings.warn(f"quasi-Monte Carlo estimates of two independent point sets differ by "
                          f"up to {info['qmc_max_diff']:.2g} per draw; raise n_qmc", stacklevel=3)
    if not np.all(np.isfinite(ll)):
        warnings.warn("some group marginal log-likelihoods are not finite", stacklevel=3)
    return ll.reshape(S, G), problem.labels, info
