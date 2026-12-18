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


def _log_i0e(k):
    return jnp.log(jax.scipy.special.i0e(k))


def _h(theta, y, mask, m, e, l, kb, sa, sc):
    """Log integrand (log-likelihood + log prior) at theta = (b, za, zc)."""
    b, za, zc = theta[0], theta[1], theta[2]
    k = jax.nn.softplus(e + sa * za)
    eta = l + sc * zc
    comp_vm = jax.nn.log_sigmoid(eta) + k * (jnp.cos(y - m - b) - 1.0) - _log_i0e(k)
    comp_u = jax.nn.log_sigmoid(-eta)
    ll = jnp.sum(mask * (jnp.logaddexp(comp_vm, comp_u) - LOG_2PI))
    lp_b = kb * (jnp.cos(b) - 1.0) - LOG_2PI - _log_i0e(kb)
    lp_z = -0.5 * (za * za + zc * zc) - LOG_2PI
    return ll + lp_b + lp_z


_grad = jax.grad(_h)
_hess = jax.hessian(_h)


def _neg_def(H, floor):
    """Eigen-decomposition of H with eigenvalues forced to be <= -floor."""
    ev, V = jnp.linalg.eigh(H)
    ev = -jnp.maximum(-ev, floor)
    return ev, V


def _one(y, mask, m, e, l, kb, sa, sc, u, logw, n_scan, n_newton):
    args = (y, mask, m, e, l, kb, sa, sc)
    # 1) start: best point of a coarse grid over (b, za, zc)
    bs = jnp.linspace(-jnp.pi, jnp.pi, n_scan, endpoint=False)
    zs = jnp.linspace(-4.0, 4.0, 9)
    grid = jnp.stack([g.reshape(-1) for g in jnp.meshgrid(bs, zs, zs, indexing="ij")], axis=1)
    hs = jax.vmap(lambda t: _h(t, *args))(grid)
    theta0 = grid[jnp.argmax(hs)]

    # 2) Newton to the mode, with a line search: try the (regularised)
    # Newton step and the normalised gradient step at 13 halvings each and
    # keep the best point (never worse than the current one).
    alphas = 2.0 ** -jnp.arange(13.0)

    def step(theta, _):
        g = _grad(theta, *args)
        ev, V = _neg_def(_hess(theta, *args), 1e-6)
        dn = -(V @ ((V.T @ g) / ev))
        dn = dn * jnp.minimum(1.0, 2.0 / jnp.maximum(jnp.linalg.norm(dn), 1e-300))
        dg = g / jnp.maximum(jnp.linalg.norm(g), 1e-300)
        cand = jnp.concatenate([theta + alphas[:, None] * dn[None, :],
                                theta + alphas[:, None] * dg[None, :],
                                theta[None, :]], axis=0)
        hc = jax.vmap(lambda t: _h(t, *args))(cand)
        return cand[jnp.argmax(hc)], None

    theta, _ = jax.lax.scan(step, theta0, None, length=n_newton)
    g = _grad(theta, *args)
    ev, V = _neg_def(_hess(theta, *args), 1e-3)
    L = V * (1.0 / jnp.sqrt(-ev))[None, :]          # Sigma = L L^T
    logdet = jnp.sum(-0.5 * jnp.log(-ev))

    # 3) adaptive Gauss-Hermite on the tensor grid
    nodes = theta[None, :] + u @ L.T                  # (Q, 3)
    hq = jax.vmap(lambda t: _h(t, *args))(nodes)
    val = logdet + logsumexp(logw + 0.5 * jnp.sum(u * u, axis=1) + hq)
    return val, jnp.max(jnp.abs(g)), theta


def _gh_grid(K):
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
                pair_chunk=512, progress=False):
    """(S, G) group-marginal log-likelihood.

    Y, M : (G, Nmax) padded angles and mask (``pad_groups``).
    m, e, l : (S, G) population linear predictors of each bat (direction,
        pre-softplus concentration, logit weight).
    kb, sa, sc : (S,) hyperparameters (mu_tag_kappa, sigma_kappa_tag,
        sigma_p_tag).
    Returns (ll, max_abs_grad_at_mode, modes) with shapes (S, G), (S, G),
    (S, G, 3).
    """
    S, G = np.shape(m)
    u, logw = _gh_grid(K)
    f = jax.jit(jax.vmap(lambda y, mk, m_, e_, l_, kb_, sa_, sc_: _one(
        y, mk, m_, e_, l_, kb_, sa_, sc_, u, logw, n_scan, n_newton)))
    gi = np.tile(np.arange(G), S)
    si = np.repeat(np.arange(S), G)
    P = S * G
    out = np.empty(P)
    gmax = np.empty(P)
    modes = np.empty((P, 3))
    Yj, Mj = jnp.asarray(Y), jnp.asarray(M)
    m, e, l = (np.asarray(a, float).reshape(-1) for a in (m, e, l))
    kb, sa, sc = (np.asarray(a, float) for a in (kb, sa, sc))
    for c0 in range(0, P, pair_chunk):
        sl = slice(c0, min(P, c0 + pair_chunk))
        idx = np.arange(sl.start, sl.stop)
        pad = pair_chunk - idx.size            # keep one compiled shape
        idx_p = np.r_[idx, np.full(pad, idx[-1])]
        v, gm, th = f(Yj[gi[idx_p]], Mj[gi[idx_p]], m[idx_p], e[idx_p], l[idx_p],
                      kb[si[idx_p]], sa[si[idx_p]], sc[si[idx_p]])
        v, gm, th = np.asarray(v), np.asarray(gm), np.asarray(th)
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
