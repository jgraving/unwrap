"""Fast kernels for group-marginal von Mises log-likelihood (LOIO).

log I0 uses the Cephes Chebyshev expansion of exp(-x) I0(x) (same as
scipy.special.i0e), so log I0(x) = log(i0e(x)) + x, evaluated inline.
"""
import math
import numpy as np
import numba as nb
from cephes_coef import I0_A, I0_B

_A = np.array(I0_A); _B = np.array(I0_B)
LOG_2PI = math.log(2 * math.pi)


@nb.njit(inline="always", fastmath=False)
def _chbevl(x, coef):
    b0 = coef[0]; b1 = 0.0; b2 = 0.0
    for i in range(1, coef.shape[0]):
        b2 = b1; b1 = b0
        b0 = x * b1 - b2 + coef[i]
    return 0.5 * (b0 - b2)


@nb.njit(inline="always")
def log_i0(x, A, B):
    x = abs(x)
    if x <= 8.0:
        return math.log(_chbevl(0.5 * x - 2.0, A)) + x
    return math.log(_chbevl(32.0 / x - 2.0, B)) - 0.5 * math.log(x) + x


@nb.njit(inline="always")
def softplus(x):
    if x > 0:
        return x + math.log1p(math.exp(-x))
    return math.log1p(math.exp(x))


@nb.njit(parallel=True, cache=True)
def _const_kernel(cy, sy, n_g, mu, eta, sd, z, logw, A, B):
    """Every predictor constant within a group. mu, eta: (S, G)."""
    S, G = mu.shape
    Q = z.shape[0]
    out = np.empty((S, G))
    for s in nb.prange(S):
        for g in range(G):
            m = mu[s, g]
            c = cy[g] * math.cos(m) + sy[g] * math.sin(m)
            e0 = eta[s, g]
            sds = sd[s]
            ng = n_g[g]
            mx = -np.inf; acc = 0.0
            for q in range(Q):          # online logsumexp over nodes
                k = softplus(e0 + sds * z[q])
                v = logw[q] + k * c - ng * (LOG_2PI + log_i0(k, A, B))
                if v > mx:
                    acc = acc * math.exp(mx - v) + 1.0; mx = v
                else:
                    acc += math.exp(v - mx)
            out[s, g] = mx + math.log(acc)
    return out


@nb.njit(parallel=True, cache=True)
def _general_kernel(y, starts, ends, mu, eta, sd, z, logw, A, B):
    """Predictors vary within a group. y sorted by group; mu, eta: (S, n)."""
    S = mu.shape[0]
    G = starts.shape[0]
    Q = z.shape[0]
    out = np.empty((S, G))
    for s in nb.prange(S):
        accq = np.zeros(Q)
        for g in range(G):
            accq[:] = 0.0
            for j in range(starts[g], ends[g]):
                c = math.cos(y[j] - mu[s, j])
                e0 = eta[s, j]
                for q in range(Q):
                    k = softplus(e0 + sd[s] * z[q])
                    accq[q] += k * c - LOG_2PI - log_i0(k, A, B)
            mx = -np.inf
            for q in range(Q):
                v = accq[q] + logw[q]
                if v > mx:
                    mx = v
            acc = 0.0
            for q in range(Q):
                acc += math.exp(accq[q] + logw[q] - mx)
            out[s, g] = mx + math.log(acc)
    return out


def gauss_hermite(n):
    z, w = np.polynomial.hermite_e.hermegauss(int(n))
    return z, np.log(w) - 0.5 * np.log(2 * np.pi)


def group_ll_const(y, codes, mu_g, eta_g, sd, n_nodes=60):
    """codes: (n,) int group index 0..G-1; mu_g, eta_g: (S, G); sd: (S,)."""
    G = mu_g.shape[1]
    n_g = np.bincount(codes, minlength=G).astype(float)
    cy = np.bincount(codes, np.cos(y), minlength=G)
    sy = np.bincount(codes, np.sin(y), minlength=G)
    z, lw = gauss_hermite(n_nodes)
    return _const_kernel(cy, sy, n_g, np.ascontiguousarray(mu_g), np.ascontiguousarray(eta_g),
                         np.ascontiguousarray(sd), z, lw, _A, _B)


def group_ll_general(y, codes, mu, eta, sd, n_nodes=60):
    order = np.argsort(codes, kind="stable")
    c = codes[order]
    starts = np.r_[0, np.flatnonzero(np.diff(c)) + 1]
    ends = np.r_[starts[1:], c.size]
    z, lw = gauss_hermite(n_nodes)
    return _general_kernel(y[order], starts, ends, np.ascontiguousarray(mu[:, order]),
                           np.ascontiguousarray(eta[:, order]), sd, z, lw, _A, _B)


from cephes_coef import I1_A, I1_B
_A1 = np.array(I1_A); _B1 = np.array(I1_B)


@nb.njit(inline="always")
def log_i0_and_ratio(x, A, B, A1, B1):
    """log I0(x) and A(x) = I1(x)/I0(x) for x >= 0, sharing the branch."""
    if x <= 8.0:
        t = 0.5 * x - 2.0
        i0e = _chbevl(t, A)
        i1e = _chbevl(t, A1) * x
        return math.log(i0e) + x, i1e / i0e
    t = 32.0 / x - 2.0
    i0s = _chbevl(t, B)
    i1s = _chbevl(t, B1)
    return math.log(i0s) - 0.5 * math.log(x) + x, i1s / i0s


@nb.njit(inline="always")
def _h_const(a, e0, c, ng, inv_var, A, B, A1, B1):
    """h(a) = log lik of the group at offset a + log prior kernel, and h', h''."""
    x = e0 + a
    k = softplus(x)
    sig = 1.0 / (1.0 + math.exp(-x))
    li0, r = log_i0_and_ratio(k, A, B, A1, B1)
    h = k * c - ng * (LOG_2PI + li0) - 0.5 * a * a * inv_var
    g = c - ng * r                                   # d/dk
    dr = 1.0 - r / k - r * r if k > 1e-8 else 0.5   # A'(k)
    h1 = sig * g - a * inv_var
    h2 = sig * (1.0 - sig) * g - sig * sig * ng * dr - inv_var
    return h, h1, h2


@nb.njit(parallel=True, cache=True)
def _const_kernel_agh(cy, sy, n_g, mu, eta, sd, z, logw, A, B, A1, B1):
    """Adaptive Gauss-Hermite: nodes centred on the mode of each group's
    integrand and scaled by its curvature (Laplace), per draw and group."""
    S, G = mu.shape
    Q = z.shape[0]
    out = np.empty((S, G))
    half_log_2pi = 0.5 * LOG_2PI
    for s in nb.prange(S):
        sds = sd[s]
        inv_var = 1.0 / (sds * sds)
        log_norm_prior = -0.5 * math.log(2 * math.pi * sds * sds)
        for g in range(G):
            m = mu[s, g]
            c = cy[g] * math.cos(m) + sy[g] * math.sin(m)
            e0 = eta[s, g]
            ng = n_g[g]
            # Newton for the mode, with step halving
            a = 0.0
            h, h1, h2 = _h_const(a, e0, c, ng, inv_var, A, B, A1, B1)
            for it in range(50):
                step = -h1 / h2 if h2 < 0 else h1 * sds * sds
                while True:
                    an = a + step
                    hn, h1n, h2n = _h_const(an, e0, c, ng, inv_var, A, B, A1, B1)
                    if hn >= h - 1e-12 or abs(step) < 1e-14:
                        break
                    step *= 0.5
                a, h, h1, h2 = an, hn, h1n, h2n
                if abs(step) < 1e-10 * (1.0 + abs(a)):
                    break
            tau = 1.0 / math.sqrt(-h2) if h2 < 0 else sds
            mx = -np.inf; acc = 0.0
            for q in range(Q):
                aq = a + tau * z[q]
                x = e0 + aq
                k = softplus(x)
                v = (logw[q] + half_log_2pi + 0.5 * z[q] * z[q]
                     + k * c - ng * (LOG_2PI + log_i0(k, A, B))
                     - 0.5 * aq * aq * inv_var + log_norm_prior)
                if v > mx:
                    acc = acc * math.exp(mx - v) + 1.0; mx = v
                else:
                    acc += math.exp(v - mx)
            out[s, g] = math.log(tau) + mx + math.log(acc)
    return out


def group_ll_const_agh(y, codes, mu_g, eta_g, sd, n_nodes=9):
    G = mu_g.shape[1]
    n_g = np.bincount(codes, minlength=G).astype(float)
    cy = np.bincount(codes, np.cos(y), minlength=G)
    sy = np.bincount(codes, np.sin(y), minlength=G)
    z, lw = gauss_hermite(n_nodes)
    return _const_kernel_agh(cy, sy, n_g, np.ascontiguousarray(mu_g), np.ascontiguousarray(eta_g),
                             np.ascontiguousarray(sd), z, lw, _A, _B, _A1, _B1)


@nb.njit(parallel=True, cache=True)
def _const_kernel_trap(cy, sy, n_g, mu, eta, sd, n_pts, half_width, A, B):
    """Brute-force reference: trapezoid on [-half_width*sd, half_width*sd]."""
    S, G = mu.shape
    out = np.empty((S, G))
    for s in nb.prange(S):
        sds = sd[s]
        da = 2 * half_width * sds / (n_pts - 1)
        lnp = -0.5 * math.log(2 * math.pi * sds * sds)
        for g in range(G):
            m = mu[s, g]
            c = cy[g] * math.cos(m) + sy[g] * math.sin(m)
            e0 = eta[s, g]; ng = n_g[g]
            mx = -np.inf; acc = 0.0
            for i in range(n_pts):
                a = -half_width * sds + i * da
                k = softplus(e0 + a)
                v = k * c - ng * (LOG_2PI + log_i0(k, A, B)) - 0.5 * a * a / (sds * sds) + lnp
                if i == 0 or i == n_pts - 1:
                    v += math.log(0.5)
                if v > mx:
                    acc = acc * math.exp(mx - v) + 1.0; mx = v
                else:
                    acc += math.exp(v - mx)
            out[s, g] = mx + math.log(acc) + math.log(da)
    return out


def group_ll_const_trap(y, codes, mu_g, eta_g, sd, n_pts=20001, half_width=10.0):
    G = mu_g.shape[1]
    n_g = np.bincount(codes, minlength=G).astype(float)
    cy = np.bincount(codes, np.cos(y), minlength=G)
    sy = np.bincount(codes, np.sin(y), minlength=G)
    return _const_kernel_trap(cy, sy, n_g, np.ascontiguousarray(mu_g), np.ascontiguousarray(eta_g),
                              np.ascontiguousarray(sd), n_pts, half_width, _A, _B)


@nb.njit(parallel=True, cache=True)
def _const_kernel_mtrap(cy, sy, n_g, mu, eta, sd, hstep, M, A, B, A1, B1):
    """Mode-centred trapezoid: 2M+1 equally spaced nodes a_hat + tau*h*i,
    tau = Laplace scale. Exponentially convergent for smooth integrands."""
    S, G = mu.shape
    out = np.empty((S, G))
    half_log_2pi = 0.5 * LOG_2PI
    for s in nb.prange(S):
        sds = sd[s]
        inv_var = 1.0 / (sds * sds)
        log_norm_prior = -0.5 * math.log(2 * math.pi * sds * sds)
        for g in range(G):
            m = mu[s, g]
            c = cy[g] * math.cos(m) + sy[g] * math.sin(m)
            e0 = eta[s, g]
            ng = n_g[g]
            # Newton for the mode, with step halving
            a = 0.0
            h, h1, h2 = _h_const(a, e0, c, ng, inv_var, A, B, A1, B1)
            for it in range(50):
                step = -h1 / h2 if h2 < 0 else h1 * sds * sds
                while True:
                    an = a + step
                    hn, h1n, h2n = _h_const(an, e0, c, ng, inv_var, A, B, A1, B1)
                    if hn >= h - 1e-12 or abs(step) < 1e-14:
                        break
                    step *= 0.5
                a, h, h1, h2 = an, hn, h1n, h2n
                if abs(step) < 1e-10 * (1.0 + abs(a)):
                    break
            tau = 1.0 / math.sqrt(-h2) if h2 < 0 else sds
            mx = -np.inf; acc = 0.0
            for q in range(-M, M + 1):
                aq = a + tau * hstep * q
                x = e0 + aq
                k = softplus(x)
                v = (k * c - ng * (LOG_2PI + log_i0(k, A, B))
                     - 0.5 * aq * aq * inv_var + log_norm_prior)
                if v > mx:
                    acc = acc * math.exp(mx - v) + 1.0; mx = v
                else:
                    acc += math.exp(v - mx)
            out[s, g] = math.log(tau * hstep) + mx + math.log(acc)
    return out



@nb.njit(parallel=True, cache=True)
def _const_kernel_sinh(cy, sy, n_g, mu, eta, sd, hstep, M, A, B, A1, B1):
    """Mode-centred sinh-mapped trapezoid (a = a_hat + tau*sinh(u)), reaching
    out to M prior SDs. Was: mode-centred trapezoid: 2M+1 equally spaced nodes a_hat + tau*h*i,
    tau = Laplace scale. Exponentially convergent for smooth integrands."""
    S, G = mu.shape
    out = np.empty((S, G))
    half_log_2pi = 0.5 * LOG_2PI
    for s in nb.prange(S):
        sds = sd[s]
        inv_var = 1.0 / (sds * sds)
        log_norm_prior = -0.5 * math.log(2 * math.pi * sds * sds)
        for g in range(G):
            m = mu[s, g]
            c = cy[g] * math.cos(m) + sy[g] * math.sin(m)
            e0 = eta[s, g]
            ng = n_g[g]
            # Newton for the mode, with step halving
            a = 0.0
            h, h1, h2 = _h_const(a, e0, c, ng, inv_var, A, B, A1, B1)
            for it in range(50):
                step = -h1 / h2 if h2 < 0 else h1 * sds * sds
                while True:
                    an = a + step
                    hn, h1n, h2n = _h_const(an, e0, c, ng, inv_var, A, B, A1, B1)
                    if hn >= h - 1e-12 or abs(step) < 1e-14:
                        break
                    step *= 0.5
                a, h, h1, h2 = an, hn, h1n, h2n
                if abs(step) < 1e-10 * (1.0 + abs(a)):
                    break
            tau = 1.0 / math.sqrt(-h2) if h2 < 0 else sds
            mx = -np.inf; acc = 0.0
            U = math.asinh((M * sds + abs(a)) / tau)
            nq = int(math.ceil(U / hstep))
            for q in range(-nq, nq + 1):
                u = hstep * q
                aq = a + tau * math.sinh(u)
                x = e0 + aq
                k = softplus(x)
                v = (math.log(math.cosh(u)) + k * c - ng * (LOG_2PI + log_i0(k, A, B))
                     - 0.5 * aq * aq * inv_var + log_norm_prior)
                if v > mx:
                    acc = acc * math.exp(mx - v) + 1.0; mx = v
                else:
                    acc += math.exp(v - mx)
            out[s, g] = math.log(tau * hstep) + mx + math.log(acc)
    return out



def group_ll_const_mtrap(y, codes, mu_g, eta_g, sd, h=0.5, M=16):
    G = mu_g.shape[1]
    n_g = np.bincount(codes, minlength=G).astype(float)
    cy = np.bincount(codes, np.cos(y), minlength=G)
    sy = np.bincount(codes, np.sin(y), minlength=G)
    return _const_kernel_mtrap(cy, sy, n_g, np.ascontiguousarray(mu_g), np.ascontiguousarray(eta_g),
                               np.ascontiguousarray(sd), float(h), int(M), _A, _B, _A1, _B1)


def group_ll_const_sinh(y, codes, mu_g, eta_g, sd, h=0.25, M=10.0):
    """M is the reach in prior SDs (float)."""
    G = mu_g.shape[1]
    n_g = np.bincount(codes, minlength=G).astype(float)
    cy = np.bincount(codes, np.cos(y), minlength=G)
    sy = np.bincount(codes, np.sin(y), minlength=G)
    return _const_kernel_sinh(cy, sy, n_g, np.ascontiguousarray(mu_g), np.ascontiguousarray(eta_g),
                              np.ascontiguousarray(sd), float(h), M, _A, _B, _A1, _B1)


@nb.njit(inline="always")
def _h_gen(a, cs, es, j0, j1, inv_var, A, B, A1, B1):
    h = -0.5 * a * a * inv_var; h1 = -a * inv_var; h2 = -inv_var
    for j in range(j0, j1):
        x = es[j] + a
        k = softplus(x)
        sig = 1.0 / (1.0 + math.exp(-x))
        li0, r = log_i0_and_ratio(k, A, B, A1, B1)
        c = cs[j]
        h += k * c - LOG_2PI - li0
        g = c - r
        dr = 1.0 - r / k - r * r if k > 1e-8 else 0.5
        h1 += sig * g
        h2 += sig * (1.0 - sig) * g - sig * sig * dr
    return h, h1, h2


@nb.njit(parallel=True, cache=True)
def _general_kernel_sinh(y, starts, ends, mu, eta, sd, hstep, M, A, B, A1, B1):
    S = mu.shape[0]; G = starts.shape[0]; n = y.shape[0]
    out = np.empty((S, G))
    for s in nb.prange(S):
        cs = np.empty(n); es = eta[s]
        for j in range(n):
            cs[j] = math.cos(y[j] - mu[s, j])
        sds = sd[s]; inv_var = 1.0 / (sds * sds)
        lnp = -0.5 * math.log(2 * math.pi * sds * sds)
        for g in range(G):
            j0 = starts[g]; j1 = ends[g]
            a = 0.0
            h, h1, h2 = _h_gen(a, cs, es, j0, j1, inv_var, A, B, A1, B1)
            for it in range(50):
                step = -h1 / h2 if h2 < 0 else h1 * sds * sds
                while True:
                    an = a + step
                    hn, h1n, h2n = _h_gen(an, cs, es, j0, j1, inv_var, A, B, A1, B1)
                    if hn >= h - 1e-12 or abs(step) < 1e-14:
                        break
                    step *= 0.5
                a, h, h1, h2 = an, hn, h1n, h2n
                if abs(step) < 1e-10 * (1.0 + abs(a)):
                    break
            tau = 1.0 / math.sqrt(-h2) if h2 < 0 else sds
            U = math.asinh((M * sds + abs(a)) / tau)
            nq = int(math.ceil(U / hstep))
            mx = -np.inf; acc = 0.0
            for q in range(-nq, nq + 1):
                u = hstep * q
                aq = a + tau * math.sinh(u)
                v = math.log(math.cosh(u)) - 0.5 * aq * aq * inv_var + lnp
                for j in range(j0, j1):
                    k = softplus(es[j] + aq)
                    v += k * cs[j] - LOG_2PI - log_i0(k, A, B)
                if v > mx:
                    acc = acc * math.exp(mx - v) + 1.0; mx = v
                else:
                    acc += math.exp(v - mx)
            out[s, g] = math.log(tau * hstep) + mx + math.log(acc)
    return out


def group_ll_general_sinh(y, codes, mu, eta, sd, h=0.25, M=10.0):
    order = np.argsort(codes, kind="stable")
    c = codes[order]
    starts = np.r_[0, np.flatnonzero(np.diff(c)) + 1]
    ends = np.r_[starts[1:], c.size]
    return _general_kernel_sinh(y[order], starts, ends, np.ascontiguousarray(mu[:, order]),
                                np.ascontiguousarray(eta[:, order]), np.ascontiguousarray(sd),
                                float(h), float(M), _A, _B, _A1, _B1)
