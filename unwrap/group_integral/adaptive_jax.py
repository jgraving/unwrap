"""JAX backend of the adaptive leave-one-group-out quadrature.

The same steps as :func:`unwrap.group_integral.adaptive.adaptive_group_ll`
(Newton's method, two-mode scan, valley split and node rules), so it runs on
a GPU when JAX has one. It is used through
``group_marginal_log_likelihood(..., backend="jax")``. It does not take a
Normal direction offset (``sigma_b``).
Install JAX with ``pip install "unwrap-circular[jax]"`` (CPU) or with JAX's CUDA build
for a GPU (``pip install "jax[cuda12]"``).

Two compiled stages per chunk: stage one finds the modes (scan, Newton,
valley), stage two sums the nodes. The node rule depends on the chunk (a
finer rule where a cell has two modes; the sinh rule's reach), so it is
chosen on the host between the stages, as in the NumPy code. Both stages run
in draw batches of one shape (the last is padded), so each problem size
compiles once; a batch that runs out of device memory halves.
"""
from functools import partial
from itertools import product
import math

import numpy as np
import jax
import jax.numpy as jnp
from jax.scipy.special import i0e, i1e

from .adaptive import KAPPA_MAX, gauss_hermite, qmc_points, sinh_rule
from .backend import LOG_2PI

# Double precision for the duration of a call, without changing the
# caller's JAX default (jax.enable_x64 is newer; older JAX has it under
# jax.experimental).
enable_x64 = getattr(jax, "enable_x64", None)
if enable_x64 is None:
    from jax.experimental import enable_x64


def log_i0(k):
    """log I0(k), without overflow."""
    return jnp.log(i0e(k)) + jnp.abs(k)


def bessel_ratio(k):
    """A(k) = I1(k)/I0(k) and A'(k)."""
    A = i1e(k) / i0e(k)
    safe = jnp.where(k > 1e-6, k, 1.0)
    dA = jnp.where(k > 1e-6, 1.0 - A / safe - A * A, 0.5)
    return A, dA


def link_derivatives(link, x):
    """Kappa and its first two derivatives at the linear predictor ``x``."""
    if link == "softplus":
        s = jax.nn.sigmoid(x)
        return jax.nn.softplus(x), s, s * (1.0 - s)
    if link == "exp":
        hi = 700.0 if x.dtype == jnp.float64 else 80.0
        k = jnp.exp(jnp.minimum(x, hi))
        return k, k, k
    if link == "identity":
        return x, jnp.ones_like(x), jnp.zeros_like(x)
    raise ValueError(f"the JAX backend does not support kappa_link {link!r}")


def group_integrand(c_u, s_u, w_u, e_u, X, grp, sd, kb, *, G, link):
    """Functions of ``theta``: the log integrand and its gradient and Hessian,
    those of :class:`unwrap.group_integral.adaptive.GroupIntegrand`."""
    d = X.shape[1]
    XX = X[:, :, None] * X[:, None, :]
    prec = 1.0 / sd ** 2
    log_prior_norm = -0.5 * jnp.sum(jnp.log(2 * jnp.pi * sd ** 2), axis=1)

    def seg(a):
        # (s, U, ...) -> (s, G, ...): sum over each group's units
        out = jax.ops.segment_sum(jnp.moveaxis(a, 1, 0), grp, num_segments=G,
                                  indices_are_sorted=True)
        return jnp.moveaxis(out, 0, 1)

    def lin(theta):
        return e_u + jnp.einsum("sud,ud->su", theta[:, grp, :], X)

    def value(theta):
        k = link_derivatives(link, lin(theta))[0]
        norm = -seg(w_u * (LOG_2PI + log_i0(k)))
        if kb is None:
            ll = norm + seg(k * c_u)
        else:
            C, Sn = seg(k * c_u) + kb[:, None], seg(k * s_u)
            ll = norm + log_i0(jnp.hypot(C, Sn)) - log_i0(kb)[:, None]
        ll = ll - 0.5 * jnp.sum(theta ** 2 * prec[:, None, :], axis=2) + log_prior_norm[:, None]
        # As in NumPy: beyond KAPPA_MAX the terms cancel to rounding noise.
        too_big = seg((k > KAPPA_MAX).astype(ll.dtype)) > 0
        return jnp.where(jnp.isfinite(ll) & ~too_big, ll, -jnp.inf)

    def derivs(theta):
        k, k1, k2 = link_derivatives(link, lin(theta))
        A, dA = bessel_ratio(k)
        if kb is None:
            gu = (c_u - w_u * A) * k1
            hu = (c_u - w_u * A) * k2 - w_u * dA * k1 ** 2
            g = seg(gu[..., None] * X)
            H = seg(hu[..., None, None] * XX)
        else:
            g = -seg((w_u * A * k1)[..., None] * X)
            H = -seg((w_u * (A * k2 + dA * k1 ** 2))[..., None, None] * XX)
            C, Sn = seg(k * c_u) + kb[:, None], seg(k * s_u)
            R = jnp.maximum(jnp.hypot(C, Sn), 1e-300 if C.dtype == jnp.float64 else 1e-30)
            dC, dS = seg((k1 * c_u)[..., None] * X), seg((k1 * s_u)[..., None] * X)
            d2C = seg((k2 * c_u)[..., None, None] * XX)
            d2S = seg((k2 * s_u)[..., None, None] * XX)
            dR = (C[..., None] * dC + Sn[..., None] * dS) / R[..., None]

            def outer(a):
                return a[..., :, None] * a[..., None, :]

            d2R = (outer(dC) + C[..., None, None] * d2C + outer(dS) + Sn[..., None, None] * d2S
                   - outer(dR)) / R[..., None, None]
            AR, dAR = bessel_ratio(R)
            g = g + AR[..., None] * dR
            H = H + dAR[..., None, None] * outer(dR) + AR[..., None, None] * d2R
        eye = jnp.eye(d, dtype=theta.dtype)
        g = g - theta * prec[:, None, :]
        H = H - prec[:, None, :, None] * eye
        bad = ~(jnp.all(jnp.isfinite(g), axis=2) & jnp.all(jnp.isfinite(H), axis=(2, 3)))
        g = jnp.where(bad[..., None], -theta * prec[:, None, :], g)
        H = jnp.where(bad[..., None, None], -prec[:, None, :, None] * eye, H)
        return g, H

    return value, derivs


@partial(jax.jit, static_argnames=("G", "link", "has_kb", "max_iter"))
def find_modes(c_u, s_u, w_u, e_u, X, grp, sd, kb, *, G, link, has_kb, max_iter):
    value, derivs = group_integrand(c_u, s_u, w_u, e_u, X, grp, sd, kb if has_kb else None,
                                    G=G, link=link)
    s = e_u.shape[0]
    d = X.shape[1]
    prec = 1.0 / sd ** 2
    floor = (1e-3 * jnp.min(prec, axis=1))[:, None] * jnp.ones((1, G), sd.dtype)

    x64 = sd.dtype == jnp.float64
    # Stopping rules: as in NumPy in double precision; in single precision
    # the change in the log integrand cannot be resolved below about 1e-7
    # of its size, and cells would otherwise retry until max_iter.
    def converging(decrement, f):
        return decrement > (1e-10 if x64 else 1e-7 * (1 + jnp.abs(f)))

    t_min = 1e-12 if x64 else 1e-6

    def precision(H):
        if d == 1:   # no eigendecomposition needed
            lam = jnp.maximum(-H[..., 0], floor[..., None])
            return lam, jnp.ones_like(H)
        lam, V = jnp.linalg.eigh(-H)
        # The sign convention of adaptive.canonical_signs.
        i = jnp.argmax(jnp.abs(V), axis=-2)[..., None, :]
        V = V * jnp.sign(jnp.take_along_axis(V, i, axis=-2))
        return jnp.maximum(lam, floor[..., None]), V

    def newton(theta):
        f = value(theta)
        t = jnp.ones((s, G), sd.dtype)
        active = jnp.ones((s, G), bool)

        def body(carry):
            it, theta, f, t, active = carry
            g, H = derivs(theta)
            lam, V = precision(H)
            dirn = jnp.einsum("sgij,sgj->sgi", V, jnp.einsum("sgji,sgj->sgi", V, g) / lam)
            dirn = jnp.clip(dirn, -4 * sd[:, None, :], 4 * sd[:, None, :])
            decrement = jnp.einsum("sgi,sgi->sg", g, dirn)
            active = active & converging(decrement, f)
            prop = theta + jnp.where(active, t, 0.0)[..., None] * dirn
            f_new = value(prop)
            ok = active & (f_new >= f - 1e-9 * (1 + jnp.abs(f)))
            theta = jnp.where(ok[..., None], prop, theta)
            f = jnp.where(ok, f_new, f)
            t = jnp.where(ok, jnp.minimum(1.0, 2 * t), jnp.where(active, 0.25 * t, t))
            active = active & (t > t_min)
            return it + 1, theta, f, t, active

        # Stops once every cell has converged, as the NumPy loop does (a
        # cell that has converged no longer moves either way).
        _, theta, f, _, _ = jax.lax.while_loop(
            lambda c: (c[0] < max_iter) & jnp.any(c[4]), body, (0, theta, f, t, active))
        lam, V = precision(derivs(theta)[1])
        return theta, lam, V

    zs = jnp.linspace(-7.0, 7.0, 57, dtype=sd.dtype)

    def at_first(a0):
        return jnp.concatenate([a0[..., None], jnp.zeros((s, G, d - 1), sd.dtype)], axis=2)

    # One scan point at a time: vectorising over the 57 points multiplies
    # the peak memory by 57.
    scan = jax.lax.map(lambda z: value(at_first(jnp.broadcast_to((sd[:, 0] * z)[:, None], (s, G)))),
                       zs)
    Z = zs.size
    peak = jnp.zeros(scan.shape, bool)
    peak = peak.at[1:-1].set((scan[1:-1] >= scan[:-2]) & (scan[1:-1] >= scan[2:]))
    peak = peak.at[0].set(scan[0] >= scan[1])
    peak = peak.at[-1].set(scan[-1] >= scan[-2])
    ranked = jnp.where(peak, scan, -jnp.inf)
    first = jnp.argmax(ranked, axis=0)
    idx = jnp.arange(Z)[:, None, None]
    ranked2 = jnp.where(idx == first[None], -jnp.inf, ranked)
    second = jnp.argmax(ranked2, axis=0)
    has_second = jnp.isfinite(jnp.max(ranked2, axis=0))
    second = jnp.where(has_second, second, first)

    def start(i):
        return at_first(sd[:, 0][:, None] * zs[i])

    m1 = newton(start(first))
    m2 = newton(start(second))
    a1, a2 = m1[0][..., 0], m2[0][..., 0]
    lo_i, hi_i = jnp.minimum(first, second), jnp.maximum(first, second)
    between = (idx > lo_i) & (idx < hi_i)
    valley_i = jnp.argmin(jnp.where(between, scan, jnp.inf), axis=0)
    valley = sd[:, 0][:, None] * zs[valley_i]
    two = has_second & jnp.any(between, axis=0) & ((a1 - valley) * (a2 - valley) < 0)
    width = jnp.maximum(jnp.minimum(jnp.abs(a1 - valley), jnp.abs(a2 - valley)) / 20.0, 1e-12)
    return m1, m2, valley, two, width


@partial(jax.jit, static_argnames=("G", "link", "has_kb", "first_mode"))
def integrate_around_mode(c_u, s_u, w_u, e_u, X, grp, sd, kb, mode, valley, two, width, U, LW, *,
                          G, link, has_kb, first_mode):
    value, _ = group_integrand(c_u, s_u, w_u, e_u, X, grp, sd, kb if has_kb else None,
                               G=G, link=link)
    theta, lam, V = mode
    L = V / jnp.sqrt(lam)[..., None, :]
    log_det_L = -0.5 * jnp.sum(jnp.log(lam), axis=2)
    sign = jnp.where(theta[..., 0] < valley, 1.0, -1.0)

    def body(acc, node_w):
        u, lw = node_w
        node = theta + jnp.einsum("sgij,j->sgi", L, u)
        v = value(node) + lw
        part = -jnp.logaddexp(0.0, -sign * (valley - node[..., 0]) / width)
        term = jnp.where(two, v + part, v if first_mode else -jnp.inf)
        return jnp.logaddexp(acc, term), None

    acc0 = jnp.full(valley.shape, -jnp.inf, valley.dtype)
    acc, _ = jax.lax.scan(body, acc0, (U, LW))
    return log_det_L + acc


@partial(jax.jit, static_argnames=("G", "link", "has_kb", "df"))
def defensive_qmc(c_u, s_u, w_u, e_u, X, grp, sd, kb, m1, m2, T1, T2, ZP, log_t_const, *,
                  G, link, has_kb, df):
    """Defensive importance sampling, as adaptive.defensive_qmc:
    each mode's Student-t points (T1, T2) and the prior points (ZP)."""
    value, _ = group_integrand(c_u, s_u, w_u, e_u, X, grp, sd, kb if has_kb else None,
                               G=G, link=link)
    d = X.shape[1]
    n_t, n_p = T1.shape[0] + T2.shape[0], ZP.shape[0]
    log_share_t = math.log(n_t / (n_t + n_p))
    log_share_p = math.log(n_p / (n_t + n_p))
    comps = []
    for theta, lam, V in (m1, m2):
        L = V / jnp.sqrt(lam)[..., None, :]
        Linv = jnp.sqrt(lam)[..., :, None] * jnp.swapaxes(V, -1, -2)
        comps.append((theta, L, Linv, -0.5 * jnp.sum(jnp.log(lam), axis=2)))
    log_prior_c = -0.5 * d * LOG_2PI - jnp.sum(jnp.log(sd), axis=1)[:, None]

    def log_q(node):
        lp = log_prior_c - 0.5 * jnp.sum((node / sd[:, None, :]) ** 2, axis=2)
        lt = []
        for theta, _, Linv, ldet in comps:
            u = jnp.einsum("sgij,sgj->sgi", Linv, node - theta)
            lt.append(log_t_const - 0.5 * (df + d) * jnp.log1p(jnp.sum(u ** 2, axis=-1) / df)
                      - ldet)
        lt = jnp.logaddexp(lt[0], lt[1]) - math.log(2.0)
        return jnp.logaddexp(lp + log_share_p, lt + log_share_t)

    def term(node):
        return value(node) - log_q(node)

    def acc_over(points, make):
        def body(acc, u):
            return jnp.logaddexp(acc, term(make(u))), None
        acc0 = jnp.full(sd.shape[:1] + (G,), -jnp.inf, sd.dtype)
        return jax.lax.scan(body, acc0, points)[0]

    total = jnp.full(sd.shape[:1] + (G,), -jnp.inf, sd.dtype)
    for (theta, L, _, _), T in zip(comps, (T1, T2)):
        total = jnp.logaddexp(total, acc_over(
            T, lambda u, theta=theta, L=L: theta + jnp.einsum("sgij,j->sgi", L, u)))
    total = jnp.logaddexp(total, acc_over(
        ZP, lambda z: jnp.broadcast_to((z[None, :] * sd)[:, None, :], sd.shape[:1] + (G, d))))
    return total - math.log(n_t + n_p)


# Draws per batch that fitted in device memory, by problem size; a batch
# that runs out of memory halves and the size that fits is remembered.
BATCH_SIZES = {}

# Draws per batch in the mode-finding stage (measured on a GTX 1080 Ti:
# 256-draw batches were about 20 times slower per draw than 32-draw ones).
MODE_BATCH_SIZE = 32


def is_out_of_memory(err):
    """Whether an exception of JAX says that the device is out of memory."""
    msg = str(err)
    return "RESOURCE_EXHAUSTED" in msg or "out of memory" in msg.lower()


def round_down_to_power_of_2(x):
    return 1 << max(0, int(x).bit_length() - 1)


def first_batch_size(U, d, itemsize):
    """Draws per batch to try first: half the device's free memory over an
    estimate of the working memory per draw (about (24 + 10 d^2) arrays of
    one draw's observations, measured on the slopes case), rounded down to a
    power of two. None where the device reports no memory limit (CPU)."""
    try:
        stats = jax.devices()[0].memory_stats() or {}
    except Exception:  # noqa: BLE001 - not every backend reports memory
        stats = {}
    limit = stats.get("bytes_limit")
    if not limit:
        return None
    free = limit - stats.get("bytes_in_use", 0)
    per_draw = U * itemsize * (24 + 10 * d * d)
    return round_down_to_power_of_2(max(1, 0.5 * free / per_draw))


def pad_nodes(Ug, LWg, multiple=8):
    """Pad the node grid to a multiple of ``multiple`` nodes with zero weight
    (log weight -inf), so the node count, which varies from chunk to chunk
    with the sinh rule's reach, takes few distinct values and compiles few
    times."""
    extra = (-Ug.shape[0]) % multiple
    if extra == 0:
        return Ug, LWg
    return (np.concatenate([Ug, np.zeros((extra, Ug.shape[1]))]),
            np.concatenate([LWg, np.full(extra, -np.inf)]))


def pad_draws(a, b):
    """Pad axis 0 to a multiple of b by repeating the last row."""
    extra = (-a.shape[0]) % b
    if extra == 0:
        return a
    return jnp.concatenate([a, jnp.repeat(a[-1:], extra, axis=0)], axis=0)


def in_batches(fn, per_draw, shared, s, b):
    """fn(*per_draw_batch, *shared) over draw batches of b (one shape, so one
    compile), concatenated and cut back to s draws."""
    padded = [jax.tree_util.tree_map(lambda a: pad_draws(a, b), x) for x in per_draw]
    outs = []
    for i in range(0, padded[0].shape[0], b):
        batch = [jax.tree_util.tree_map(lambda a: a[i:i + b], x) for x in padded]
        outs.append(fn(*batch, *shared))
    out = jax.tree_util.tree_map(lambda *xs: jnp.concatenate(xs, axis=0)[:s], *outs)
    jax.block_until_ready(out)
    return out


def adaptive_group_ll(c_u, s_u, w_u, e_u, X, starts, sd, kb, link, *, rule, n_nodes, step,
                      reach, n_qmc=1024, max_iter=60, dtype="float64"):
    """JAX twin of :func:`unwrap.group_integral.adaptive.adaptive_group_ll` (``link`` by name).

    The draws run in batches. A batch that runs out of device memory is
    retried at half the size, and the size that fits is remembered for the
    rest of the session. The node rule is still chosen over all the draws
    passed in, as in the NumPy code.
    """
    if not isinstance(link, str):
        raise ValueError("the JAX backend needs kappa_link by name")
    x64 = dtype == "float64"
    with enable_x64(x64):
        dt = jnp.float64 if x64 else jnp.float32
        s = e_u.shape[0]
        U_n, d = X.shape
        G = int(np.asarray(starts).size)
        grp = np.repeat(np.arange(G), np.diff(np.r_[starts, U_n]))
        has_kb = kb is not None
        draws = [jnp.asarray(c_u, dt), jnp.asarray(s_u, dt), jnp.asarray(e_u, dt),
                 jnp.asarray(sd, dt), jnp.asarray(kb if has_kb else np.zeros(s), dt)]
        shared = [jnp.asarray(np.broadcast_to(w_u, (U_n,)), dt), jnp.asarray(X, dt),
                  jnp.asarray(grp)]

        def modes(c, sn, e, sdv, k, w, Xa, g):
            return find_modes(c, sn, w, e, Xa, g, sdv, k, G=G, link=link, has_kb=has_kb,
                              max_iter=int(max_iter))

        def contribution(first_mode, Ug, LWg):
            def f(c, sn, e, sdv, k, mode, valley, two, width, w, Xa, g):
                return integrate_around_mode(c, sn, w, e, Xa, g, sdv, k, mode, valley, two, width,
                                             Ug, LWg, G=G, link=link, has_kb=has_kb,
                                             first_mode=first_mode)
            return f

        key = (U_n, d, G, dtype)
        if key not in BATCH_SIZES:
            start = first_batch_size(U_n, d, 8 if x64 else 4)
            if start is not None:
                BATCH_SIZES[key] = start
        # One batch shape for every chunk and call (the last, smaller chunk
        # is padded rather than compiled again); a call with fewer draws
        # than the batch uses the next power of two above its draw count.
        b = BATCH_SIZES.get(key, s)
        if s < b:
            b = min(b, 1 << (s - 1).bit_length())
        while True:
            try:
                # Newton runs until the slowest cell of a batch converges, so
                # the mode stage uses small batches; the node sums use b.
                m1, m2, valley, two, width = in_batches(modes, draws, shared, s,
                                                        min(b, MODE_BATCH_SIZE))
                if rule == "qmc":
                    from scipy.special import gammaln

                    df = 3.0
                    (T1, T2), ZP = qmc_points(n_qmc, d, df, 0, 2)
                    log_t_const = float(gammaln((df + d) / 2) - gammaln(df / 2)
                                        - 0.5 * d * np.log(df * np.pi))
                    pts = [jnp.asarray(a, dt) for a in (T1, T2, ZP)]

                    def qmc(c, sn, e, sdv, k, mo1, mo2, w, Xa, g):
                        return defensive_qmc(c, sn, w, e, Xa, g, sdv, k, mo1, mo2, *pts,
                                             jnp.asarray(log_t_const, dt), G=G, link=link,
                                             has_kb=has_kb, df=df)

                    res = in_batches(qmc, draws + [m1, m2], shared, s, b)
                    return np.asarray(res, dtype=float)
                any_two = bool(jnp.any(two))
                out = []
                for first_mode, mode in ((True, m1), (False, m2)):
                    theta, lam, _ = mode
                    if rule == "sinh":
                        r = float(jnp.max((reach * jnp.max(draws[3], axis=1)[:, None]
                                           + jnp.max(jnp.abs(theta), axis=2))
                                          * jnp.sqrt(jnp.max(lam, axis=2))))
                        h = step * (0.4 if any_two else 1.0)
                        u1, lw1 = sinh_rule(h, min(max(r, 4.0), 1e5))
                    elif rule == "gauss_hermite":
                        z, lw = gauss_hermite(n_nodes + (4 if any_two else 0))
                        u1, lw1 = z, lw + 0.5 * z ** 2 + 0.5 * LOG_2PI
                    else:
                        raise ValueError(f"unknown rule {rule!r}")
                    grid = list(product(range(u1.size), repeat=d))
                    Ug, LWg = pad_nodes(np.array([[u1[i] for i in q] for q in grid]),
                                        np.array([sum(lw1[i] for i in q) for q in grid]))
                    Ug, LWg = jnp.asarray(Ug, dt), jnp.asarray(LWg, dt)
                    out.append(in_batches(contribution(first_mode, Ug, LWg),
                                          draws + [mode, valley, two, width], shared, s, b))
                break
            except Exception as err:  # noqa: BLE001 - only out-of-memory is retried
                if not is_out_of_memory(err):
                    raise
                if b == 1:
                    raise MemoryError(
                        "backend='jax' ran out of device memory with a single draw "
                        f"({U_n} observations, {d} concentration effects); use "
                        "backend='numpy' or a device with more memory") from err
                b = max(1, b // 2)
                BATCH_SIZES[key] = b
        res = jnp.logaddexp(out[0], out[1])
        return np.asarray(res, dtype=float)
