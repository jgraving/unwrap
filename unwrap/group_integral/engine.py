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
from .normal_direction import WIDEST
from .likelihood import check_structure, log_integrand, structure_from_effects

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


def _x64(backend):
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


def marginal_log_likelihood(y, group, mu, eta, logit, effects, scales, cholesky, *,
                            uniform, kappa_link="softplus", backend="jax", float32=False,
                            rule=None, n_t=61, reach=7.0, n_b=9, n_circle=25, n_qmc=2048, qmc_tol=1e-2,
                            pair_batch=128, node_block=256, n_newton=30, n_polish=1, seed=0):
    """(S, G) log-likelihood of each group with its effects integrated out.

    ``mu``, ``eta``, ``logit``: (S, n, K) arrays (``logit`` may be None).
    ``scales``: per effect, the (S,) population SD (Normal) or concentration
    (von Mises). ``cholesky``: (S, En, En) Cholesky factor of the Normal
    effects' covariance, or None for independent effects with SD ``scales``.
    Returns ``(ll, labels, info)``; ``info`` reports the rule, the largest
    gradient at the mode, the QMC two-set difference and float64 retries.
    """
    S, n, K = mu.shape
    # A Normal direction intercept beyond WIDEST is uniform on the circle.
    scales = {i: np.minimum(v, WIDEST) if effects[i].target == "mu" and effects[i].x is None
              and not effects[i].circular else v for i, v in scales.items()}
    st = structure_from_effects(
        effects, K, uniform, logit is not None, kappa_link, independent=cholesky is None,
        widest=max((float(np.max(scales[i])) for i, e in enumerate(effects)
                    if e.target == "mu" and e.x is None and not e.circular), default=0.0))
    problem = check_structure(st)
    if problem:
        raise ValueError(problem)
    which = choose_rule(st, rule)
    if which == "qmc":
        warnings.warn(f"{st.n_effects} group effects: integrating by quasi-Monte Carlo "
                      "importance sampling; check info['qmc_max_diff']", stacklevel=3)

    labels, idx, mask = pad_groups(group)
    G = labels.size
    E = st.n_effects
    X = [None if e.x is None else np.asarray(e.x, float).reshape(-1) for e in effects]
    first = idx[:, 0]

    def per_group(a):
        """(S, G, K) when ``a`` (S, n, K) is constant within every group, else None."""
        if a is None:
            return None
        g = a[:, first, :]
        full = g[:, np.repeat(np.arange(G), mask.sum(1)), :]
        obs = idx[mask]
        return g if np.allclose(a[:, obs, :], full, rtol=1e-12, atol=1e-12) else None

    grouped = {name: per_group(a) for name, a in (("mu", mu), ("eta", eta), ("logit", logit))}
    kb = np.stack([scales[i] for i in st.circular_index], axis=1) if st.circular_index else np.zeros((S, 0))
    En = len(st.normal_index)
    if cholesky is None:
        L = np.zeros((S, En, En))
        for a, i in enumerate(st.normal_index):
            L[:, a, a] = scales[i]
    else:
        L = np.asarray(cholesky, float).reshape(S, En, En)

    with _x64(backend):
        B64 = get_backend(backend, "float64")
        B_nodes = get_backend(backend, "float32") if float32 else B64
        grid = rules.scan_grid(st.circular, seed=seed)
        grid_blocks = rules._blocks(grid, 256, 0.0)
        qmc_sets = None
        if which == "qmc":
            qmc_sets = [rules.qmc_points(E, st.circular, n_qmc, 3.0, seed + 11 * r) for r in (1, 2)]

        def device(B, a, dtype=None):
            return B.asarray(a, dtype=dtype)

        def arrays(B):
            d = {"y": device(B, np.asarray(y, float)), "kb": device(B, kb), "L": device(B, L),
                 "X": tuple(None if x is None else device(B, x) for x in X),
                 "idx": B.xp.asarray(idx), "mask": B.xp.asarray(mask)}
            for name, a in (("mu", mu), ("eta", eta), ("logit", logit)):
                src = grouped[name] if grouped[name] is not None else a
                d[name] = None if src is None else device(B, src)
            return d

        def gather(B, A, s_idx, g_idx):
            ii = A["idx"][g_idx]                                     # (P, Nmax)
            data = {"y": A["y"][ii], "mask": A["mask"][g_idx],
                    "X": tuple(None if x is None else x[ii] for x in A["X"]),
                    "kb": A["kb"][s_idx], "L": A["L"][s_idx]}
            for name in ("mu", "eta", "logit"):
                if A[name] is None:
                    continue
                if grouped[name] is not None:
                    data[name] = A[name][s_idx, g_idx][:, None, :]   # (P, 1, K)
                else:
                    data[name] = A[name][s_idx[:, None], ii]         # (P, N, K)
            return data

        def mode_stage(B, A, s_idx, g_idx, theta0, n_iter):
            """Scan and Newton (``theta0`` None), or Newton from ``theta0``."""
            data = gather(B, A, s_idx, g_idx)
            h = lambda th: log_integrand(B, st, data, th)  # noqa: E731
            P = s_idx.shape[0]
            if E == 0:
                return (B.xp.zeros((P, 0)), B.xp.zeros((P,)), B.xp.ones((P, 0)),
                        B.xp.zeros((P, 0, 0)))
            theta, g, lam, V = rules.find_mode(
                B, h, B.asarray(grid_blocks), P, E, n_newton=n_iter,
                theta0=None if theta0 is None else B.asarray(theta0))
            return theta, B.xp.max(B.xp.abs(g), axis=-1), lam, V

        def node_stage(B, A, s_idx, g_idx, theta, lam, V):
            data = gather(B, A, s_idx, g_idx)
            h = lambda th: log_integrand(B, st, data, th)  # noqa: E731
            theta, lam, V = (B.asarray(a) for a in (theta, lam, V))
            if which == "none":
                v = h(theta)
                return v, B.xp.zeros_like(v)
            if which == "nested":
                v = rules.nested(B, h, theta, lam, V, st.outer, st.inner, n_t=n_t, reach=reach,
                                 n_b=n_b, n_circle=n_circle, circular=st.circular,
                                 node_block=node_block)
                return v, B.xp.zeros_like(v)
            ests = [rules.importance_qmc(B, h, theta, lam, V, st.circular, t, p, node_block=node_block)
                    for t, p in qmc_sets]
            v = B.xp.logaddexp(ests[0], ests[1]) - math.log(2.0)
            return v, B.xp.abs(ests[0] - ests[1])

        A64 = arrays(B64)
        A_nodes = arrays(B_nodes) if float32 else A64
        if float32:
            # The scan and Newton's method in single precision, then a few
            # Newton steps in double precision from there: double precision
            # is slow on consumer GPUs, and this keeps the mode exact.
            scan32 = B_nodes.jit(lambda A, s, g: mode_stage(B_nodes, A, s, g, None, n_newton)[0])
            polish = B64.jit(lambda A, s, g, t0: mode_stage(B64, A, s, g, t0, n_polish))

            def mode_fn(A, s, g):
                return polish(A, s, g, scan32(A_nodes, s, g))
        else:
            mode_fn = B64.jit(lambda A, s, g: mode_stage(B64, A, s, g, None, n_newton))
        node_fn = B_nodes.jit(lambda A, s, g, t, lam, V: node_stage(B_nodes, A, s, g, t, lam, V))
        node64_fn = (B64.jit(lambda A, s, g, t, lam, V: node_stage(B64, A, s, g, t, lam, V))
                     if float32 else node_fn)

        pairs_s = np.repeat(np.arange(S), G)
        pairs_g = np.tile(np.arange(G), S)
        Ptot = pairs_s.size
        out = np.empty(Ptot)
        gmax = np.empty(Ptot)
        qdiff = np.zeros(Ptot)
        retries = 0
        t_mode = t_nodes = 0.0
        for c0 in range(0, Ptot, pair_batch):
            sl = np.arange(c0, min(Ptot, c0 + pair_batch))
            pad = pair_batch - sl.size
            sel = np.r_[sl, np.full(pad, sl[-1])]
            s_i = B64.xp.asarray(pairs_s[sel])
            g_i = B64.xp.asarray(pairs_g[sel])
            t0 = time.perf_counter()
            theta, gm, lam, V = mode_fn(A64, s_i, g_i)
            gm = np.asarray(gm, float)
            t1 = time.perf_counter()
            v, dq = node_fn(A_nodes, s_i, g_i, theta, lam, V)
            v = np.asarray(v, float)
            t_mode += t1 - t0
            t_nodes += time.perf_counter() - t1
            dq = np.asarray(dq, float)
            bad = ~np.isfinite(v[:sl.size])
            if float32 and bad.any():
                retries += int(bad.sum())
                v64, dq64 = node64_fn(A64, s_i, g_i, theta, lam, V)
                v = np.where(np.isfinite(v), v, np.asarray(v64, float))
                dq = np.where(np.isfinite(np.asarray(v64)), dq, np.asarray(dq64, float))
            out[sl] = v[:sl.size]
            gmax[sl] = np.asarray(gm, float)[:sl.size]
            qdiff[sl] = dq[:sl.size]

    info = {"rule": which, "n_effects": E, "max_grad_at_mode": float(gmax.max()) if Ptot else 0.0,
            "float64_retries": retries, "seconds_mode": round(t_mode, 2),
            "seconds_nodes": round(t_nodes, 2)}
    if which == "qmc":
        info["qmc_max_diff"] = float(qdiff.max())
        if info["qmc_max_diff"] > qmc_tol:
            warnings.warn(f"quasi-Monte Carlo estimates of two independent point sets differ by "
                          f"up to {info['qmc_max_diff']:.2g} per draw; raise n_qmc", stacklevel=3)
    if not np.all(np.isfinite(out)):
        warnings.warn("some group marginal log-likelihoods are not finite", stacklevel=3)
    return out.reshape(S, G), labels, info
