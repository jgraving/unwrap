"""Integration rules for a group's effects, around the mode of the integrand.

All functions take a backend ``B``, the log integrand ``h`` (pairs ->
value, ``theta`` of shape (..., P, D)) and work on a batch of P pairs.

* :func:`find_mode`: the best point of a coarse scan, refined by Newton's
  method with a line search (never accepting a worse point).
* :func:`nested`: a sinh-mapped trapezoid over the "outer" coordinates
  (concentration and weight effects) and, at each outer node, a rule over the
  "inner" coordinates (direction effects) around their conditional mode: one
  turn of the circle for a direction intercept (:func:`circle_rule`), adaptive
  Gauss-Hermite for a slope. Deterministic; used for up to 3 coordinates.
* :func:`importance_qmc`: defensive importance sampling with randomized
  quasi-Monte Carlo points, from a Student-t on the mode and its curvature
  mixed with the population distribution. Used above 3 coordinates; it is
  run on two independent point sets, whose difference is reported as a
  convergence diagnostic.
"""
from __future__ import annotations

import math
from itertools import product

import numpy as np

from .backend import LOG_2PI


# ---------------------------------------------------------------------------
# Node sets built on the host (shared by every pair)
# ---------------------------------------------------------------------------
def scan_grid(circular, max_points=4096, seed=0):
    """Starting points for the mode search, (Q, D): a product grid (24 angles
    for a von Mises coordinate, 9 values in [-4, 4] for a standard normal one)
    or, if that is larger than ``max_points``, scrambled Sobol points."""
    axes = [np.linspace(-math.pi, math.pi, 24, endpoint=False) if c else np.linspace(-4, 4, 9)
            for c in circular]
    if int(np.prod([a.size for a in axes])) <= max_points:
        return np.array(list(product(*axes)), float).reshape(-1, len(circular))
    from scipy.stats import norm, qmc

    q = qmc.Sobol(len(circular), scramble=True, seed=seed).random_base2(10)
    pts = np.where(np.array(circular), (q - 0.5) * 2 * math.pi, 1.5 * norm.ppf(np.clip(q, 1e-9, 1 - 1e-9)))
    return np.vstack([np.zeros((1, len(circular))), pts])


def gauss_hermite_tensor(n, d):
    """(n**d, d) nodes and log weights for the integral of f(u) du over R^d,
    as sum exp(logw) f(u) (the Gaussian factor is folded into the weights)."""
    z, w = np.polynomial.hermite_e.hermegauss(int(n))
    lw = np.log(w) + 0.5 * z * z
    if d == 0:
        return np.zeros((1, 0)), np.zeros(1)
    u = np.array(list(product(z, repeat=d)), float).reshape(-1, d)
    logw = np.array([sum(c) for c in product(lw, repeat=d)], float)
    return u, logw


def qmc_points(d, circular, n_points, df, seed):
    """One randomized point set for :func:`importance_qmc`: ``(t, prior)`` with
    ``t`` Student-t points (n, d) in units of the mode's scale and ``prior``
    points (n / 4, d) from the population (uniform angle, standard normal)."""
    from scipy.stats import chi2, norm, qmc

    m = int(math.ceil(math.log2(max(int(n_points), 8))))
    q = np.clip(qmc.Sobol(d + 1, scramble=True, seed=seed).random_base2(m), 1e-12, 1 - 1e-12)
    t = norm.ppf(q[:, :d]) * np.sqrt(df / chi2.ppf(q[:, d], df))[:, None]
    qp = np.clip(qmc.Sobol(d, scramble=True, seed=seed + 7919).random_base2(max(m - 2, 1)),
                 1e-12, 1 - 1e-12)
    prior = np.where(np.array(circular), (qp - 0.5) * 2 * math.pi, norm.ppf(qp))
    return t, prior


def circle_rule(xp, u, scale, n):
    """Offsets from the mode for ``n`` points ``u`` evenly spaced over one
    turn, and the log of their weights.

    ``b = 2 atan(s tan(u / 2))`` maps the circle onto itself and puts the
    points where an integrand of width ``scale`` is, and with ``s = 1``, for
    a flat one, leaves them evenly spaced. The integrand stays periodic and
    smooth in ``u``, so the sum converges geometrically (a trapezoid rule on
    the circle), and every angle counts once.
    """
    s = xp.minimum(3.0 * scale, 1.0)
    half = 0.5 * u
    weight = s / (xp.cos(half) ** 2 + (s * xp.sin(half)) ** 2) * 2 * math.pi / n
    return 2.0 * xp.arctan2(s * xp.sin(half), xp.cos(half)), xp.log(weight)


def split_into_blocks(a, size, fill):
    """Split the leading axis of ``a`` into blocks of ``size`` (padding the
    last with ``fill``): (n_blocks, size, ...)."""
    n = a.shape[0]
    nb = max(1, -(-n // size))
    pad = nb * size - n
    if pad:
        a = np.concatenate([a, np.full((pad,) + a.shape[1:], fill, a.dtype)], axis=0)
    return a.reshape((nb, size) + a.shape[1:])


# ---------------------------------------------------------------------------
# Mode
# ---------------------------------------------------------------------------
def precision_eigen(B, H, floor):
    """Eigen-decomposition of -H with eigenvalues at least ``floor``.

    1x1 and 2x2 matrices in closed form: batched ``eigh`` of tiny matrices
    is slow on GPUs, and the inner rule calls this at every outer node.
    """
    xp = B.xp
    d = H.shape[-1]
    if d == 1:
        lam = -H[..., 0]
        V = xp.ones_like(H)
    elif d == 2:
        a, b, c = -H[..., 0, 0], -H[..., 0, 1], -H[..., 1, 1]
        mid, rad = 0.5 * (a + c), xp.sqrt(0.25 * (a - c) ** 2 + b * b)
        lam = xp.stack([mid - rad, mid + rad], axis=-1)
        # eigenvector of the smaller eigenvalue, (cos t, sin t)
        t = 0.5 * xp.arctan2(2 * b, a - c) + 0.5 * math.pi
        c1, s1 = xp.cos(t), xp.sin(t)
        V = xp.stack([xp.stack([c1, -s1], axis=-1), xp.stack([s1, c1], axis=-1)], axis=-2)
    else:
        lam, V = xp.linalg.eigh(-H)
    return xp.maximum(lam, floor), V


def find_mode(B, h, grid_blocks, P, D, n_newton=60, theta0=None):
    """Mode of ``h`` per pair: best scan point (or ``theta0``), then damped
    Newton's method.

    Returns ``(theta, g, lam, V)``: the mode (P, D), the gradient there and
    the eigen-decomposition of the negative Hessian (eigenvalues >= 1e-3).
    """
    xp = B.xp

    def scan_body(carry, block):
        best_v, best_t = carry
        pts = xp.broadcast_to(block[0][:, None, :], (block[0].shape[0], P, D))
        v = h(pts)                                            # (Q, P)
        v = xp.where(xp.isfinite(v), v, -xp.inf)
        i = xp.argmax(v, axis=0)
        vi = xp.take_along_axis(v, i[None, :], axis=0)[0]
        ti = block[0][i]
        better = vi > best_v
        return xp.where(better, vi, best_v), xp.where(better[:, None], ti, best_t)

    if theta0 is None:
        init = (xp.full((P,), -xp.inf, dtype=B.dtype), xp.zeros((P, D), dtype=B.dtype))
        _, theta = B.scan_blocks(scan_body, init, (grid_blocks,))
    else:
        theta = theta0

    alphas = xp.asarray(2.0 ** -np.arange(13.0), dtype=B.dtype)
    dims = tuple(range(D))

    def step(_, theta):
        g, H = B.grad_hess(h, theta, dims)
        lam, V = precision_eigen(B, H, 1e-6)
        dn = xp.einsum("pij,pj->pi", V, xp.einsum("pji,pj->pi", V, g) / lam)
        dn = dn * xp.minimum(1.0, 2.0 / xp.maximum(xp.linalg.norm(dn, axis=-1), 1e-300))[:, None]
        dg = g / xp.maximum(xp.linalg.norm(g, axis=-1), 1e-300)[:, None]
        cand = xp.concatenate([theta[None] + alphas[:, None, None] * dn[None],
                               theta[None] + alphas[:, None, None] * dg[None],
                               theta[None]], axis=0)          # (27, P, D)
        hc = h(cand)
        hc = xp.where(xp.isfinite(hc), hc, -xp.inf)
        i = xp.argmax(hc, axis=0)
        return xp.take_along_axis(cand, i[None, :, None], axis=0)[0]

    theta = B.fori(n_newton, step, theta)
    g, H = B.grad_hess(h, theta, dims)
    lam, V = precision_eigen(B, H, 1e-3)
    return theta, g, lam, V


# ---------------------------------------------------------------------------
# Nested rule (up to 3 coordinates)
# ---------------------------------------------------------------------------
def nested(B, h, theta, lam, V, outer, inner, *, circular=(), n_t=61, reach=7.0, n_b=9,
           n_circle=25, n_inner_newton=4, scale_mult=3.0, node_block=256):
    """log of the integral of exp(h) for each pair, by the nested rule.

    Outer coordinates: ``theta_j = c_j + s_j sinh(t)``, with ``n_t`` evenly
    spaced ``t`` reaching ``reach`` population SDs beyond the mode ``c_j``,
    and ``s_j = scale_mult / sqrt(precision_jj)`` (the conditional scale at
    the mode, at most ``scale_mult``). The sinh map puts nodes densely near
    the mode and still reaches far tails, which matters when the likelihood
    flattens out (a mixture weight going to 1). Inner coordinates: at each
    outer node, a few Newton steps to their conditional mode, then, on the
    conditional Laplace scale, ``n_circle`` points around the circle for a
    direction intercept (``circular``) and ``n_b`` Gauss-Hermite nodes for a
    slope.
    """
    xp = B.xp
    P, D = theta.shape
    H = -xp.einsum("pij,pj,pkj->pik", V, lam, V)             # regularised Hessian
    # The direction intercepts first, so that a slope follows them.
    inner = tuple(sorted(inner, key=lambda i: not (circular and circular[i])))
    on_circle = [bool(circular and circular[i]) for i in inner]
    d_o, d_i = len(outer), len(inner)

    # Outer nodes per pair: (Q_o, P, d_o) and log weights (Q_o, P).
    if d_o:
        axes, logws = [], []
        for j in outer:
            c = theta[:, j]
            s = scale_mult / xp.sqrt(xp.maximum(-H[:, j, j], 1.0))
            T = xp.arcsinh((reach + xp.abs(c)) / s)
            t = xp.linspace(-1.0, 1.0, n_t, dtype=B.dtype)[:, None] * T[None, :]   # (n_t, P)
            dt = 2.0 * T / (n_t - 1)
            axes.append(c[None, :] + s[None, :] * xp.sinh(t))
            logws.append(xp.log(s[None, :] * xp.cosh(t) * dt[None, :]))
        idx = np.array(list(product(range(n_t), repeat=d_o)), int)          # (Q_o, d_o)
        nodes = xp.stack([axes[a][idx[:, a]] for a in range(d_o)], axis=-1)
        logw = sum(logws[a][idx[:, a]] for a in range(d_o))
    else:
        nodes = xp.zeros((1, P, 0), dtype=B.dtype)
        logw = xp.zeros((1, P), dtype=B.dtype)

    Q = nodes.shape[0]
    node_block = min(node_block, Q)
    nb = max(1, -(-Q // node_block))
    pad = nb * node_block - Q
    if pad:
        nodes = xp.concatenate([nodes, xp.zeros((pad, P, d_o), dtype=B.dtype)], axis=0)
        logw = xp.concatenate([logw, xp.full((pad, P), -xp.inf, dtype=B.dtype)], axis=0)
    nodes = nodes.reshape((nb, node_block, P, d_o))
    logw = logw.reshape((nb, node_block, P))

    u_gh, lw_gh = gauss_hermite_tensor(n_b, d_i)
    u_gh = xp.asarray(u_gh, dtype=B.dtype)
    lw_gh = xp.asarray(lw_gh, dtype=B.dtype)
    if any(on_circle):
        z, w = np.polynomial.hermite_e.hermegauss(int(n_b))
        turn = 2 * math.pi * (np.arange(n_circle) + 0.5) / n_circle - math.pi
        grid = np.array(list(product(*(turn if c else z for c in on_circle))), float)
        gh_w = np.array(list(product(*(np.zeros(n_circle) if c else np.log(w) + 0.5 * z * z
                                       for c in on_circle))), float)
        grid, gh_w = xp.asarray(grid, dtype=B.dtype), xp.asarray(gh_w, dtype=B.dtype)

    def circle_shift(lam_i, V_i):
        """Offsets of the inner coordinates and their log weights, ``(Kq, ...,
        d_i)`` and ``(Kq, ...)``: the first on its own scale, and the second on its
        scale given the first, around its mean given the first."""
        cov = xp.einsum("...ij,...j,...kj->...ik", V_i, 1.0 / lam_i, V_i)
        shifts, logw, slope = [], 0.0, 0.0
        for a in range(d_i):
            var = cov[..., a, a]
            if a:
                slope = cov[..., 0, 1] / cov[..., 0, 0]
                var = xp.maximum(var - slope * cov[..., 0, 1], 1e-12)
            sd = xp.sqrt(var)
            u = grid[:, a].reshape((-1,) + (1,) * sd.ndim)
            if on_circle[a]:
                s, lw = circle_rule(xp, u, sd, n_circle)
            else:
                s, lw = u * sd, xp.log(sd) + gh_w[:, a].reshape(u.shape)
            shifts.append(s + (slope * shifts[0] if a else 0.0))
            logw = logw + lw
        return xp.stack(shifts, axis=-1), logw

    def inner_value(th):
        """log integral over the inner coordinates at the outer node ``th``."""
        if not d_i:
            return h(th)

        def newton(_, th):
            g, Hi = B.grad_hess(h, th, inner)
            lam_i, V_i = precision_eigen(B, Hi, 1.0)
            step = xp.einsum("...ij,...j->...i", V_i, xp.einsum("...ji,...j->...i", V_i, g) / lam_i)
            step = xp.clip(step, -0.5, 0.5)
            for a, i in enumerate(inner):
                th = (th.at[..., i].add(step[..., a]) if hasattr(th, "at")
                      else add_to_coordinate(th, i, step[..., a]))
            return th

        th = B.fori(n_inner_newton, newton, th)
        _, Hi = B.grad_hess(h, th, inner)
        lam_i, V_i = precision_eigen(B, Hi, 1.0)
        if any(on_circle):
            shift, lw = circle_shift(lam_i, V_i)
        else:
            Lc = V_i / xp.sqrt(lam_i)[..., None, :]             # inner = mode + Lc u
            shift = xp.einsum("...ij,qj->q...i", Lc, u_gh)      # (Kq, ..., d_i)
            lw = (lw_gh.reshape((-1,) + (1,) * (lam_i.ndim - 1))
                  - 0.5 * xp.sum(xp.log(lam_i), axis=-1))
        full = xp.broadcast_to(th[None], (shift.shape[0],) + th.shape)
        for a, i in enumerate(inner):
            full = (full.at[..., i].add(shift[..., a]) if hasattr(full, "at")
                    else add_to_coordinate(full, i, shift[..., a]))
        vals = h(full)                                          # (Kq, ..., P)
        return B.logsumexp(lw + vals, axis=0)

    def body(acc, block):
        nd, lw = block                                          # (Bk, P, d_o), (Bk, P)
        th = xp.broadcast_to(theta[None], (nd.shape[0], P, D))
        for a, j in enumerate(outer):
            th = (th.at[..., j].set(nd[..., a]) if hasattr(th, "at")
                  else set_coordinate(th, j, nd[..., a]))
        v = inner_value(th)
        tot = B.logsumexp(xp.where(xp.isfinite(v), lw + v, -xp.inf), axis=0)
        return xp.logaddexp(acc, tot)

    return B.scan_blocks(body, xp.full((P,), -xp.inf, dtype=B.dtype), (nodes, logw))


def set_coordinate(a, i, v):
    """A copy of the NumPy array ``a`` with ``a[..., i] = v`` (JAX has ``.at[...].set``)."""
    a = np.array(a, copy=True)
    a[..., i] = v
    return a


def add_to_coordinate(a, i, v):
    """A copy of the NumPy array ``a`` with ``v`` added to ``a[..., i]`` (JAX has
    ``.at[...].add``)."""
    a = np.array(a, copy=True)
    a[..., i] = a[..., i] + v
    return a


# ---------------------------------------------------------------------------
# Importance sampling with quasi-Monte Carlo points (more than 3 coordinates)
# ---------------------------------------------------------------------------
def importance_qmc(B, h, theta, lam, V, circular, t_pts, prior_pts, *, df=3.0, node_block=256):
    """log of the integral of exp(h) per pair by defensive importance sampling.

    The proposal mixes a Student-t (``df`` degrees of freedom) on the mode
    and its Laplace covariance (4/5 of the points) with the population
    distribution (1/5: uniform angle, standard normal otherwise), which keeps
    the estimate sound when mass lies away from the mode (Hesterberg 1995,
    Technometrics 37:185; Owen and Zhou 2000, JASA 95:135). Angles drawn
    from the Student-t are wrapped, and their density sums the wraps.
    """
    xp = B.xp
    P, D = theta.shape
    n_t, n_p = t_pts.shape[0], prior_pts.shape[0]
    log_share_t = math.log(n_t / (n_t + n_p))
    log_share_p = math.log(n_p / (n_t + n_p))
    L = V / xp.sqrt(lam)[:, None, :]                            # theta = mode + L u
    Linv = xp.sqrt(lam)[:, :, None] * xp.swapaxes(V, -1, -2)
    log_det = -0.5 * xp.sum(xp.log(lam), axis=-1)               # log |L|
    from scipy.special import gammaln

    # A Python float: a NumPy one would turn single precision into double.
    log_t_const = float(gammaln((df + D) / 2) - gammaln(df / 2)
                        - 0.5 * D * math.log(df * math.pi))
    circ = np.array(circular, bool)
    shifts = np.array(list(product(*[(-2, -1, 0, 1, 2) if c else (0,) for c in circ])), float)
    shifts = xp.asarray(shifts * 2 * math.pi, dtype=B.dtype)    # (M, D)
    circ_x = xp.asarray(circ)

    def wrap(x):
        return xp.where(circ_x, (x + math.pi) % (2 * math.pi) - math.pi, x)

    def log_q(x):                                                # x (..., P, D)
        lt = []
        for m in range(shifts.shape[0]):
            u = xp.einsum("pij,...pj->...pi", Linv, x + shifts[m] - theta)
            lt.append(log_t_const - 0.5 * (df + D) * xp.log1p(xp.sum(u * u, axis=-1) / df) - log_det)
        lt = B.logsumexp(xp.stack(lt, axis=0), axis=0)
        lp = xp.sum(xp.where(circ_x, -LOG_2PI, -0.5 * x * x - 0.5 * LOG_2PI), axis=-1)
        return xp.logaddexp(log_share_t + lt, log_share_p + lp)

    t_pts = xp.asarray(t_pts, dtype=B.dtype)
    prior_pts = xp.asarray(prior_pts, dtype=B.dtype)
    x_t = wrap(theta[None] + xp.einsum("pij,qj->qpi", L, t_pts))        # (n_t, P, D)
    x_p = xp.broadcast_to(prior_pts[:, None, :], (n_p, P, D))
    x = xp.concatenate([x_t, x_p], axis=0)
    Q = x.shape[0]
    nb = max(1, -(-Q // node_block))
    pad = nb * node_block - Q
    valid = xp.concatenate([xp.ones((Q,), bool), xp.zeros((pad,), bool)])
    if pad:
        x = xp.concatenate([x, xp.zeros((pad, P, D), dtype=B.dtype)], axis=0)
    x = x.reshape((nb, node_block, P, D))
    valid = valid.reshape((nb, node_block))

    def body(acc, block):
        xb, ok = block
        v = h(xb) - log_q(xb)
        v = xp.where(ok[:, None] & xp.isfinite(v), v, -xp.inf)
        return xp.logaddexp(acc, B.logsumexp(v, axis=0))

    tot = B.scan_blocks(body, xp.full((P,), -xp.inf, dtype=B.dtype), (x, valid))
    return tot - math.log(n_t + n_p)
