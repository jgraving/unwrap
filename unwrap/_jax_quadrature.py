"""JAX backend of the adaptive group integral (``unwrap.inference``).

A port of ``unwrap.inference._adaptive_group_ll``: the same integrand, the
same mode search (a scan along the first effect, then damped Newton's method
from the two highest peaks), and the same rules (``"qmc"``, ``"sinh"``,
``"gauss_hermite"``), with the same nodes, so it agrees with the NumPy code
to rounding. Derivatives come from automatic differentiation instead of the
hand-written gradient and Hessian. Everything is vectorized over draws and
groups, so it runs on a GPU where JAX has one.

Nothing here is specific to a model: any number of concentration effects
(group intercept and slopes) with independent Normal population
distributions, an optional von Mises direction offset integrated in closed
form, and the softplus, exp or identity inverse link. Requires ``jax`` (the
``jax`` extra); computations are in float64.
"""

from functools import lru_cache, partial

import numpy as np

_LOG_2PI = float(np.log(2.0 * np.pi))


def _jax():
    try:
        import jax
    except ImportError as err:  # pragma: no cover - exercised without jax
        raise ImportError(
            'backend="jax" needs JAX: pip install "unwrap[jax]" (or jax[cuda12] for a GPU)'
        ) from err
    jax.config.update("jax_enable_x64", True)
    return jax


def _link(kappa_link):
    import jax.numpy as jnp

    if kappa_link == "softplus":
        return lambda x: jnp.logaddexp(0.0, x)
    if kappa_link == "exp":
        return lambda x: jnp.exp(jnp.minimum(x, 700.0))
    if kappa_link == "identity":
        return lambda x: x
    raise ValueError(f'backend="jax" supports the softplus, exp and identity links, '
                     f"not {kappa_link!r}")


@lru_cache(maxsize=None)
def _kernels(kappa_link, has_kb, n_groups, kappa_max, max_iter):
    """Jitted per-chunk functions for one link, direction-offset setting and group count."""
    jax = _jax()
    import jax.numpy as jnp
    from jax.scipy.special import i0e, logsumexp

    link = _link(kappa_link)

    def log_i0(x):
        return jnp.log(i0e(x)) + jnp.abs(x)

    def value_raw(theta, c, s, w, e, X, grp, kb, sd):
        """One draw: log integrand (G,) at theta (G, d), and whether a group
        has a node beyond kappa_max."""
        seg = lambda a: jax.ops.segment_sum(a, grp, num_segments=n_groups,  # noqa: E731
                                            indices_are_sorted=True)
        x = e + jnp.sum(theta[grp] * X, axis=-1)
        k = link(x)
        norm = -seg(w * (_LOG_2PI + log_i0(k)))
        if has_kb:
            C, Sn = seg(k * c) + kb, seg(k * s)
            ll = norm + log_i0(jnp.hypot(C, Sn)) - log_i0(kb)
        else:
            ll = norm + seg(k * c)
        ll = ll - 0.5 * jnp.sum((theta / sd) ** 2, axis=-1) \
            - 0.5 * jnp.sum(jnp.log(2 * jnp.pi * sd ** 2))
        too_big = seg((k > kappa_max).astype(x.dtype)) > 0
        return ll, too_big

    def value(theta, *a):
        ll, too_big = value_raw(theta, *a)
        return jnp.where(jnp.isfinite(ll) & ~too_big, ll, -jnp.inf)

    def derivs(theta, c, s, w, e, X, grp, kb, sd):
        """Per-group gradient (G, d) and Hessian (G, d, d). The groups are
        independent, so the Hessian's blocks come from d forward passes
        that move effect i of every group at once."""
        f = lambda th: jnp.sum(value_raw(th, c, s, w, e, X, grp, kb, sd)[0])  # noqa: E731
        g_fn = jax.grad(f)
        d = theta.shape[1]
        g = g_fn(theta)
        cols = [jax.jvp(g_fn, (theta,), (jnp.zeros_like(theta).at[:, i].set(1.0),))[1]
                for i in range(d)]
        H = jnp.stack(cols, axis=-1)                       # (G, d, d)
        prec = 1.0 / sd ** 2
        bad = ~(jnp.isfinite(g).all(axis=1) & jnp.isfinite(H).all(axis=(1, 2)))
        g = jnp.where(bad[:, None], -theta * prec, g)
        H = jnp.where(bad[:, None, None], -jnp.diag(prec)[None], H)
        return g, 0.5 * (H + jnp.swapaxes(H, 1, 2))

    def precision(H, floor):
        lam, V = jnp.linalg.eigh(-H)
        # The sign convention of unwrap.inference._canonical_signs.
        i = jnp.argmax(jnp.abs(V), axis=-2)[..., None, :]
        return jnp.maximum(lam, floor), V * jnp.sign(jnp.take_along_axis(V, i, axis=-2))

    def newton(theta, args):
        sd = args[-1]
        floor = 1e-3 * jnp.min(1.0 / sd ** 2)
        f = value(theta, *args)
        G = theta.shape[0]

        def body(_, state):
            theta, f, t, active = state
            g, H = derivs(theta, *args)
            lam, V = precision(H, floor)
            dirn = jnp.einsum("gij,gj->gi", V, jnp.einsum("gji,gj->gi", V, g) / lam)
            dirn = jnp.clip(dirn, -4 * sd, 4 * sd)
            decrement = jnp.sum(g * dirn, axis=1)
            active = active & (decrement > 1e-10)
            prop = theta + jnp.where(active, t, 0.0)[:, None] * dirn
            f_new = value(prop, *args)
            ok = active & (f_new >= f - 1e-9 * (1 + jnp.abs(f)))
            theta = jnp.where(ok[:, None], prop, theta)
            f = jnp.where(ok, f_new, f)
            t = jnp.where(ok, jnp.minimum(1.0, 2 * t), jnp.where(active, 0.25 * t, t))
            active = active & (t > 1e-12)
            return theta, f, t, active

        theta, f, _, _ = jax.lax.fori_loop(
            0, max_iter, body, (theta, f, jnp.ones(G), jnp.ones(G, bool)))
        g, H = derivs(theta, *args)
        lam, V = precision(H, floor)
        return theta, f, lam, V

    zs = np.linspace(-7.0, 7.0, 57)

    def modes_one(c, s, w, e, X, grp, kb, sd):
        """One draw: the scan along effect 0 and Newton's method from its two
        highest peaks (as the NumPy code)."""
        args = (c, s, w, e, X, grp, kb, sd)
        d = X.shape[1]

        def at(z):
            th = jnp.zeros((n_groups, d)).at[:, 0].set(sd[0] * z)
            return value(th, *args)

        scan = jax.vmap(at)(jnp.asarray(zs))               # (Z, G)
        inner = (scan[1:-1] >= scan[:-2]) & (scan[1:-1] >= scan[2:])
        peak = jnp.concatenate([(scan[0] >= scan[1])[None], inner,
                                (scan[-1] >= scan[-2])[None]])
        ranked = jnp.where(peak, scan, -jnp.inf)
        first = jnp.argmax(ranked, axis=0)
        ranked2 = ranked.at[first, jnp.arange(n_groups)].set(-jnp.inf)
        second = jnp.argmax(ranked2, axis=0)
        has_second = jnp.isfinite(ranked2[second, jnp.arange(n_groups)])
        second = jnp.where(has_second, second, first)
        start = lambda i: jnp.zeros((n_groups, d)).at[:, 0].set(sd[0] * jnp.asarray(zs)[i])  # noqa: E731
        m1 = newton(start(first), args)
        m2 = newton(start(second), args)
        a1, a2 = m1[0][:, 0], m2[0][:, 0]
        lo_i, hi_i = jnp.minimum(first, second), jnp.maximum(first, second)
        idx = jnp.arange(zs.size)[:, None]
        between = (idx > lo_i) & (idx < hi_i)
        valley = sd[0] * jnp.asarray(zs)[jnp.argmin(jnp.where(between, scan, jnp.inf), axis=0)]
        two = has_second & between.any(axis=0) & ((a1 - valley) * (a2 - valley) < 0)
        width = jnp.maximum(jnp.minimum(jnp.abs(a1 - valley), jnp.abs(a2 - valley)) / 20.0,
                            1e-12)
        return m1, m2, valley, two, width

    in_axes = (0, 0, None, 0, None, None, 0, 0)
    modes = jax.jit(jax.vmap(modes_one, in_axes=in_axes))

    def qmc_one(m1, m2, t_u, z_p, log_t_const, df, c, s, w, e, X, grp, kb, sd):
        """One draw: defensive importance sampling (as ``_defensive_qmc``)."""
        args = (c, s, w, e, X, grp, kb, sd)
        d = X.shape[1]
        n_t, n_p = t_u.shape[0], z_p.shape[0]
        log_share_t = jnp.log(n_t / (n_t + n_p))
        log_share_p = jnp.log(n_p / (n_t + n_p))
        comps = []
        for theta, _, lam, V in (m1, m2):
            L = V / jnp.sqrt(lam)[:, None, :]
            Linv = jnp.sqrt(lam)[:, :, None] * jnp.swapaxes(V, -1, -2)
            comps.append((theta, L, Linv, -0.5 * jnp.sum(jnp.log(lam), axis=1)))
        log_prior_c = -0.5 * d * _LOG_2PI - jnp.sum(jnp.log(sd))

        def log_q(node):
            lp = log_prior_c - 0.5 * jnp.sum((node / sd) ** 2, axis=1)
            lt = []
            for theta, _, Linv, ldet in comps:
                u = jnp.einsum("gij,gj->gi", Linv, node - theta)
                lt.append(log_t_const - 0.5 * (df + d) * jnp.log1p(jnp.sum(u ** 2, axis=1) / df)
                          - ldet)
            lt = logsumexp(jnp.stack(lt), axis=0) - jnp.log(len(comps))
            return jnp.logaddexp(lp + log_share_p, lt + log_share_t)

        def term(node):
            return value(node, *args) - log_q(node)

        # Student-t points alternate between the two modes (point i uses
        # mode i % 2), then the prior points.
        tu2 = t_u.reshape(n_t // 2, 2, d)
        t_terms = jax.lax.map(
            lambda pair: jnp.stack([
                term(comps[0][0] + jnp.einsum("gij,j->gi", comps[0][1], pair[0])),
                term(comps[1][0] + jnp.einsum("gij,j->gi", comps[1][1], pair[1]))]),
            tu2).reshape(n_t, n_groups)
        p_terms = jax.lax.map(lambda z: term(jnp.broadcast_to(z * sd, (n_groups, d))), z_p)
        return logsumexp(jnp.concatenate([t_terms, p_terms]), axis=0) - jnp.log(n_t + n_p)

    qmc = jax.jit(jax.vmap(qmc_one, in_axes=(0, 0, None, None, None, None) + in_axes))

    def grid_one(m1, m2, valley, two, width, nodes1, nodes2, c, s, w, e, X, grp, kb, sd):
        """One draw: the tensor-product rule around each mode (its own nodes
        ``(u, log w)``), split at the valley."""
        args = (c, s, w, e, X, grp, kb, sd)
        contributions = []
        for m, ((theta, _, lam, V), (u1, lw_q)) in enumerate(((m1, nodes1), (m2, nodes2))):
            L = V / jnp.sqrt(lam)[:, None, :]
            log_det_L = -0.5 * jnp.sum(jnp.log(lam), axis=1)
            sign = jnp.where(theta[:, 0] < valley, 1.0, -1.0)

            def term(u_lw):
                u, lw = u_lw
                node = theta + jnp.einsum("gij,j->gi", L, u)
                v = value(node, *args) + lw
                part = -jnp.logaddexp(0.0, -sign * (valley - node[:, 0]) / width)
                return jnp.where(two, v + part, v if m == 0 else -jnp.inf)

            terms = jax.lax.map(term, (u1, lw_q))
            contributions.append(log_det_L + logsumexp(terms, axis=0))
        return jnp.logaddexp(contributions[0], contributions[1])

    grid = jax.jit(jax.vmap(grid_one, in_axes=(0, 0, 0, 0, 0, None, None) + in_axes))
    return modes, qmc, grid


@lru_cache(maxsize=None)
def _qmc_points(n_points, d, df, seed):
    """The Sobol points of ``unwrap.inference._defensive_qmc`` (same seeds)."""
    from scipy.special import gammaln
    from scipy.stats import chi2, norm, qmc

    m = int(np.ceil(np.log2(max(int(n_points), 8))))
    q = np.clip(qmc.Sobol(d + 1, scramble=True, seed=seed).random_base2(m), 1e-12, 1 - 1e-12)
    t_u = norm.ppf(q[:, :d]) * np.sqrt(df / chi2.ppf(q[:, d], df))[:, None]
    qp = np.clip(qmc.Sobol(d, scramble=True, seed=seed + 1).random_base2(m - 2),
                 1e-12, 1 - 1e-12)
    log_t_const = gammaln((df + d) / 2) - gammaln(df / 2) - 0.5 * d * np.log(df * np.pi)
    return t_u, norm.ppf(qp), float(log_t_const)


def adaptive_group_ll(c_u, s_u, w_u, e_u, X, starts, sd, kb, kappa_link, *, rule, n_nodes,
                      step, reach, n_qmc=1024, max_iter=60, kappa_max=1e8, df=3.0, seed=0):
    """``unwrap.inference._adaptive_group_ll`` on JAX; same arguments and result (s, G)."""
    from itertools import product

    jax = _jax()
    import jax.numpy as jnp

    from .inference import _gauss_hermite, _sinh_rule

    s, U = e_u.shape
    d = X.shape[1]
    G = int(np.asarray(starts).size)
    grp = np.repeat(np.arange(G), np.diff(np.r_[starts, U]))
    has_kb = kb is not None
    modes, qmc, grid = _kernels(kappa_link, has_kb, G, float(kappa_max), int(max_iter))
    a = (jnp.asarray(c_u, float), jnp.asarray(s_u, float), jnp.asarray(w_u, float),
         jnp.asarray(e_u, float), jnp.asarray(X, float), jnp.asarray(grp),
         jnp.asarray(kb if has_kb else np.zeros(s), float), jnp.asarray(sd, float))
    m1, m2, valley, two, width = modes(*a)
    if rule == "qmc":
        t_u, z_p, log_t_const = _qmc_points(int(n_qmc), d, float(df), int(seed))
        out = qmc(m1, m2, jnp.asarray(t_u), jnp.asarray(z_p), log_t_const, float(df), *a)
        return np.asarray(out)
    any_two = bool(np.asarray(two).any())
    if rule == "sinh":
        sd_np = np.asarray(sd)
        h = step * (0.4 if any_two else 1.0)
        rules = []
        for m in (m1, m2):
            # Reach out to `reach` prior SDs (plus the mode) in every
            # direction, per mode, as the NumPy code.
            th, lm = np.asarray(m[0]), np.asarray(m[2])
            r = float(np.max((reach * sd_np.max(axis=1)[:, None] + np.abs(th).max(axis=2))
                             * np.sqrt(lm.max(axis=2))))
            rules.append(_sinh_rule(h, min(max(r, 4.0), 1e5)))
    elif rule == "gauss_hermite":
        z, lw = _gauss_hermite(n_nodes + (4 if any_two else 0))
        rules = [(z[:, None], lw + 0.5 * z ** 2 + 0.5 * _LOG_2PI)] * 2
    else:
        raise ValueError(f"unknown rule {rule!r}")
    nodes = [tuple(jnp.asarray(v) for v in _tensor(u1, lw1, d, product)) for u1, lw1 in rules]
    return np.asarray(grid(m1, m2, valley, two, width, nodes[0], nodes[1], *a))


def _tensor(u1, lw1, d, product):
    """The d-fold tensor product of a one-dimensional rule: nodes (Q, d), log weights (Q,)."""
    idx = np.array(list(product(range(u1.shape[0]), repeat=d)))
    return u1[idx, 0], np.sum(lw1[idx], axis=1)
