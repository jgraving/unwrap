"""Group-marginal log-likelihood of the bat von Mises-uniform (vMU) mixture.

For draw s and bat g this computes

    log p(y_g | theta_s) = log int prod_j f(y_j | b, a, c) p(b) p(a) p(c) db da dc

    f(y | b, a, c) = w VonMises(y | m + b, softplus(e + a)) + (1 - w) / (2 pi),
    w = sigmoid(l + c),
    b ~ VonMises(0, kb),  a ~ Normal(0, sa),  c ~ Normal(0, sc),

where m, e, l are the bat's population-level linear predictors (intercept plus
its treatment contrast; constant within a bat). These are the bat's three
offsets (mu_tag, eta_kappa_tag * sigma_kappa_tag, logit_p_tag * sigma_p_tag)
replaced by their population distributions, so the result scores the bat as a
new animal: the quantity leave-one-individual-out (LOIO) cross-validation needs.

There is no closed form (the mixture breaks the von Mises integral over b), so
the integral is done by adaptive Gauss-Hermite quadrature in three dimensions:
a coarse scan over b for a start, Newton's method to the mode of the integrand
(in b, a / sa, c / sc), then a K^3 tensor grid of Gauss-Hermite nodes placed
on the Laplace covariance at the mode (Liu and Pierce 1994). ``brute_force``
gives a dense trapezoid reference for checks.
"""
from __future__ import annotations

import numpy as np
import jax
import jax.numpy as jnp
from jax.scipy.special import logsumexp

jax.config.update("jax_enable_x64", True)

LOG_2PI = float(np.log(2.0 * np.pi))


def log_i0e(k):
    return jnp.log(jax.scipy.special.i0e(k))


def log_integrand(theta, y, mask, m, e, l, kb, sa, sc):
    """Log integrand (log-likelihood + log prior) at theta = (b, za, zc)."""
    b, za, zc = theta[0], theta[1], theta[2]
    k = jax.nn.softplus(e + sa * za)
    eta = l + sc * zc
    comp_vm = jax.nn.log_sigmoid(eta) + k * (jnp.cos(y - m - b) - 1.0) - log_i0e(k)
    comp_u = jax.nn.log_sigmoid(-eta)
    ll = jnp.sum(mask * (jnp.logaddexp(comp_vm, comp_u) - LOG_2PI))
    lp_b = kb * (jnp.cos(b) - 1.0) - LOG_2PI - log_i0e(kb)
    lp_z = -0.5 * (za * za + zc * zc) - LOG_2PI
    return ll + lp_b + lp_z


integrand_gradient = jax.grad(log_integrand)
integrand_hessian = jax.hessian(log_integrand)


def negative_definite_eigh(H, floor):
    """Eigen-decomposition of H with eigenvalues forced to be <= -floor."""
    ev, V = jnp.linalg.eigh(H)
    ev = -jnp.maximum(-ev, floor)
    return ev, V


def group_marginal(y, mask, m, e, l, kb, sa, sc, u, logw, n_scan, n_newton, qmc=None, nested=None):
    args = (y, mask, m, e, l, kb, sa, sc)
    # 1) start: best point of a coarse grid over (b, za, zc)
    bs = jnp.linspace(-jnp.pi, jnp.pi, n_scan, endpoint=False, dtype=y.dtype)
    zs = jnp.linspace(-4.0, 4.0, 9, dtype=y.dtype)
    grid = jnp.stack([g.reshape(-1) for g in jnp.meshgrid(bs, zs, zs, indexing="ij")], axis=1)
    hs = jax.vmap(lambda t: log_integrand(t, *args))(grid)
    theta0 = grid[jnp.argmax(hs)]

    # 2) Newton to the mode, with a line search: try the (regularised)
    # Newton step and the normalised gradient step at 13 halvings each and
    # keep the best point (never worse than the current one).
    alphas = (2.0 ** -jnp.arange(13.0)).astype(y.dtype)

    def step(theta, _):
        g = integrand_gradient(theta, *args)
        ev, V = negative_definite_eigh(integrand_hessian(theta, *args), 1e-6)
        dn = -(V @ ((V.T @ g) / ev))
        dn = dn * jnp.minimum(1.0, 2.0 / jnp.maximum(jnp.linalg.norm(dn), 1e-300))
        dg = g / jnp.maximum(jnp.linalg.norm(g), 1e-300)
        cand = jnp.concatenate([theta + alphas[:, None] * dn[None, :],
                                theta + alphas[:, None] * dg[None, :],
                                theta[None, :]], axis=0)
        hc = jax.vmap(lambda t: log_integrand(t, *args))(cand)
        return cand[jnp.argmax(hc)], None

    theta, _ = jax.lax.scan(step, theta0, None, length=n_newton)
    g = integrand_gradient(theta, *args)
    ev, V = negative_definite_eigh(integrand_hessian(theta, *args), 1e-3)
    L = V * (1.0 / jnp.sqrt(-ev))[None, :]          # Sigma = L L^T
    logdet = jnp.sum(-0.5 * jnp.log(-ev))

    if nested is not None:
        return nested_rule(theta, ev, V, g, args, *nested)
    if qmc is None:
        # 3a) adaptive Gauss-Hermite on the tensor grid
        nodes = theta[None, :] + u @ L.T              # (Q, 3)
        hq = jax.vmap(lambda t: log_integrand(t, *args))(nodes)
        val = logdet + logsumexp(logw + 0.5 * jnp.sum(u * u, axis=1) + hq)
        return val, jnp.max(jnp.abs(g)), theta

    # 3b) defensive importance sampling (randomized QMC): a Student-t on the
    # mode and its Laplace covariance, mixed with the population (prior)
    # distribution, which covers tails the Laplace scale misses (a bat whose
    # weight or concentration likelihood flattens out, so that direction is
    # bounded only by the prior).
    u_t, z_p, df, log_share_t, log_share_p = qmc
    sd = jnp.array([1.5 / jnp.sqrt(kb), 1.0, 1.0])  # prior part; b's VM prior, widened
    Linv = (jnp.sqrt(-ev)[:, None]) * V.T
    log_t_const = (jax.scipy.special.gammaln((df + 3) / 2) - jax.scipy.special.gammaln(df / 2)
                   - 1.5 * jnp.log(df * jnp.pi))
    nodes = jnp.concatenate([theta[None, :] + u_t @ L.T, z_p * sd[None, :]], axis=0)
    uu = (nodes - theta[None, :]) @ Linv.T
    log_t = log_t_const - 0.5 * (df + 3) * jnp.log1p(jnp.sum(uu * uu, axis=1) / df) - logdet
    log_p = -1.5 * LOG_2PI - jnp.sum(jnp.log(sd)) - 0.5 * jnp.sum((nodes / sd[None, :]) ** 2, axis=1)
    log_q = jnp.logaddexp(log_share_t + log_t, log_share_p + log_p)
    hq = jax.vmap(lambda t: log_integrand(t, *args))(nodes)
    val = logsumexp(hq - log_q) - jnp.log(nodes.shape[0])
    return val, jnp.max(jnp.abs(g)), theta


def nested_rule(theta, ev, V, g, args, n_t, reach, zb, logwb, n_inner_newton, batch, scale_mult):
    """Nested rule: a sinh-mapped trapezoid over the concentration and weight
    offsets (za, zc), and for each of those nodes 1-D adaptive Gauss-Hermite
    over the direction offset b around its conditional mode.

    The (za, zc) part of the integrand is not Gaussian: as the weight w -> 1
    the likelihood flattens out (the tail is bounded only by the prior), and
    a curved ridge trades concentration against the weight. The grid
    za = za* + s_a sinh(t) (and the same for zc), with t evenly spaced and
    s the conditional Laplace scale at the global mode, is fine near the
    mode and reaches +-``reach`` prior SDs, so it covers both. b is narrow
    and close to Gaussian given (za, zc).
    """
    H = (V * ev[None, :]) @ V.T
    s_ = scale_mult / jnp.sqrt(jnp.maximum(-jnp.diag(H)[1:], 1.0))

    def axis(center, scale):
        T = jnp.arcsinh((reach + jnp.abs(center)) / scale)
        t = jnp.linspace(-T, T, n_t)
        h = t[1] - t[0]
        w = jnp.log(scale * jnp.cosh(t) * h)
        return center + scale * jnp.sinh(t), w

    za, wa = axis(theta[1], s_[0])
    zc, wc = axis(theta[2], s_[1])
    ZA, ZC = jnp.meshgrid(za, zc, indexing="ij")
    W = (wa[:, None] + wc[None, :]).reshape(-1)
    outer = jnp.stack([ZA.reshape(-1), ZC.reshape(-1)], axis=1)

    hb = lambda b, a, c: log_integrand(jnp.stack([b, a, c]), *args)
    d1 = jax.grad(hb)
    d2 = jax.grad(d1)

    def inner(ac):
        a, c = ac[0], ac[1]

        def newton(b, _):
            g1, g2 = d1(b, a, c), d2(b, a, c)
            step = -g1 / jnp.minimum(g2, -1.0)
            return b + jnp.clip(step, -0.5, 0.5), None

        b, _ = jax.lax.scan(newton, theta[0], None, length=n_inner_newton)
        sb = 1.0 / jnp.sqrt(jnp.maximum(-d2(b, a, c), 1.0))
        vals = jax.vmap(lambda z: hb(b + sb * z, a, c))(zb)
        return jnp.log(sb) + logsumexp(logwb + 0.5 * zb * zb + vals)

    vals = jax.lax.map(inner, outer, batch_size=batch)
    return logsumexp(W + vals), jnp.max(jnp.abs(g)), theta


def qmc_points(m_t, df=3.0, seed=0):
    """2**m_t Student-t points and 2**(m_t - 2) standard normal points
    (scrambled Sobol), shared by every draw and bat."""
    from scipy.stats import chi2, norm, qmc as sq
    q = np.clip(sq.Sobol(4, scramble=True, seed=seed + 2).random_base2(m_t), 1e-12, 1 - 1e-12)
    u_t = norm.ppf(q[:, :3]) * np.sqrt(df / chi2.ppf(q[:, 3], df))[:, None]
    qp = np.clip(sq.Sobol(3, scramble=True, seed=seed + 1).random_base2(m_t - 2), 1e-12, 1 - 1e-12)
    z_p = norm.ppf(qp)
    n_t, n_p = len(u_t), len(z_p)
    return (jnp.asarray(u_t), jnp.asarray(z_p), df,
            float(np.log(n_t / (n_t + n_p))), float(np.log(n_p / (n_t + n_p))))


def gauss_hermite_grid(K):
    z, w = np.polynomial.hermite_e.hermegauss(K)    # weight exp(-z^2 / 2)
    grids = np.meshgrid(z, z, z, indexing="ij")
    u = np.stack([g.reshape(-1) for g in grids], axis=1)
    lw = np.log(w)
    lws = np.meshgrid(lw, lw, lw, indexing="ij")
    logw = np.sum([g.reshape(-1) for g in lws], axis=0)
    return jnp.asarray(u), jnp.asarray(logw)


def pad_groups(y, group):
    """(G, Nmax) padded angles and mask, sorted group labels."""
    y = np.asarray(y, float)
    labels, codes = np.unique(np.asarray(group), return_inverse=True)
    counts = np.bincount(codes)
    Y = np.zeros((labels.size, counts.max()))
    M = np.zeros_like(Y)
    for g in range(labels.size):
        yy = y[codes == g]
        Y[g, : yy.size] = yy
        M[g, : yy.size] = 1.0
    return Y, M, labels


def marginal_ll(Y, M, m, e, l, kb, sa, sc, *, K=9, n_scan=36, n_newton=60,
                pair_chunk=512, progress=False, rule="nested", m_qmc=12, qmc_seed=0,
                n_t=61, reach=7.0, K_b=9, n_inner_newton=4, batch=256, scale_mult=3.0,
                float32=False):
    """(S, G) group-marginal log-likelihood.

    Y, M : (G, Nmax) padded angles and mask (``pad_groups``).
    m, e, l : (S, G) population linear predictors of each bat (direction,
        pre-softplus concentration, logit weight).
    kb, sa, sc : (S,) hyperparameters (mu_tag_kappa, sigma_kappa_tag,
        sigma_p_tag).
    rule : "nested" (default; see ``nested_rule``: n_t x n_t sinh-trapezoid nodes
        over (za, zc) reaching +-``reach`` prior SDs, K_b Gauss-Hermite nodes
        over b), "qmc" or "gauss_hermite". On the real bats both of the
        latter fail on some draws (a brute-force grid showed errors of 2.4
        for Gauss-Hermite and 0.2 to 14 for QMC), because of the flat
        weight tail and the ridge described in ``nested_rule``. On bat 7588,
        n_t=61 is within 0.002 per draw of n_t=101 and n_t=81 within 4e-5;
        n_t=81 matches the brute-force grid to 1e-4.
    float32 : compute in single precision (much faster on GPUs).
        "qmc": defensive importance sampling with 2**m_qmc Student-t points
        around the mode plus a quarter as many prior points (randomized
        QMC, scramble seed ``qmc_seed``). "gauss_hermite": K**3 adaptive
        Gauss-Hermite nodes on the Laplace covariance, which converges
        slowly for bats whose weight or concentration likelihood flattens
        out (its tail is then bounded only by the prior).
    Returns (ll, max_abs_grad_at_mode, modes) with shapes (S, G), (S, G),
    (S, G, 3).
    """
    S, G = np.shape(m)
    dt = jnp.float32 if float32 else jnp.float64
    u, logw = gauss_hermite_grid(K)
    u, logw = u.astype(dt), logw.astype(dt)
    qmc = qmc_points(m_qmc, seed=qmc_seed) if rule == "qmc" else None
    nested = None
    if rule == "nested":
        zb, wb = np.polynomial.hermite_e.hermegauss(K_b)
        nested = (n_t, reach, jnp.asarray(zb, dt), jnp.asarray(np.log(wb), dt), n_inner_newton, batch, scale_mult)
    f = jax.jit(jax.vmap(lambda y, mk, m_, e_, l_, kb_, sa_, sc_: group_marginal(
        y, mk, m_, e_, l_, kb_, sa_, sc_, u, logw, n_scan, n_newton, qmc, nested)))
    gi = np.tile(np.arange(G), S)
    si = np.repeat(np.arange(S), G)
    P = S * G
    out = np.empty(P)
    gmax = np.empty(P)
    modes = np.empty((P, 3))
    Yj, Mj = jnp.asarray(Y, dt), jnp.asarray(M, dt)
    npdt = np.float32 if float32 else np.float64
    m, e, l = (np.asarray(a, npdt).reshape(-1) for a in (m, e, l))
    kb, sa, sc = (np.asarray(a, npdt) for a in (kb, sa, sc))
    for c0 in range(0, P, pair_chunk):
        sl = slice(c0, min(P, c0 + pair_chunk))
        idx = np.arange(sl.start, sl.stop)
        pad = pair_chunk - idx.size            # keep one compiled shape
        idx_p = np.r_[idx, np.full(pad, idx[-1])]
        v, gm, th = f(Yj[gi[idx_p]], Mj[gi[idx_p]], m[idx_p], e[idx_p], l[idx_p],
                      kb[si[idx_p]], sa[si[idx_p]], sc[si[idx_p]])
        if c0 == 0 and progress:
            print("  computing in", v.dtype, flush=True)
        v, gm, th = np.asarray(v, float), np.asarray(gm, float), np.asarray(th, float)
        out[sl], gmax[sl], modes[sl] = v[: idx.size], gm[: idx.size], th[: idx.size]
        if progress:
            print(f"  pairs {sl.stop}/{P}", flush=True)
    return out.reshape(S, G), gmax.reshape(S, G), modes.reshape(S, G, 3)


def brute_force(y, m, e, l, kb, sa, sc, *, nb=721, nz=241, zmax=8.0):
    """Dense trapezoid reference for one (draw, bat): b over the full circle
    (periodic trapezoid), za and zc over [-zmax, zmax]. NumPy, chunked over b."""
    from scipy.special import i0e, logsumexp as lse
    y = np.asarray(y, float)
    bs = np.linspace(-np.pi, np.pi, nb, endpoint=False)
    zs = np.linspace(-zmax, zmax, nz)
    dz = zs[1] - zs[0]
    wz = np.full(nz, dz); wz[[0, -1]] *= 0.5
    k = np.logaddexp(0.0, e + sa * zs)                       # (nz,)
    eta = l + sc * zs                                         # (nz,)
    lsig = -np.logaddexp(0.0, -eta); lsig_m = -np.logaddexp(0.0, eta)
    lp_b = kb * (np.cos(bs) - 1.0) - LOG_2PI - np.log(i0e(kb))
    lp_z = -0.5 * zs ** 2 - 0.5 * LOG_2PI
    tot = []
    for bi, b in enumerate(bs):
        cosr = np.cos(y - m - b) - 1.0                        # (n,)
        vm = k[:, None] * cosr[None, :] - np.log(i0e(k))[:, None]   # (nza, n)
        # (nza, nzc, n)
        lv = np.logaddexp(vm[:, None, :] + lsig[None, :, None], lsig_m[None, :, None])
        ll = lv.sum(-1) - y.size * LOG_2PI
        h = ll + lp_z[:, None] + lp_z[None, :] + np.log(wz)[:, None] + np.log(wz)[None, :]
        tot.append(lse(h) + lp_b[bi])
    return float(lse(np.array(tot)) + np.log(2 * np.pi / nb))
