"""Adaptive integral of a von Mises group over its concentration effects.

For one von Mises likelihood, a group's effects are a direction offset, which
has a closed form (von Mises) or is summed over the circle (Normal,
:mod:`unwrap.group_integral.normal_direction`), and ``d`` Normal effects
``theta`` on the concentration (an intercept and slopes).
:func:`adaptive_group_ll` integrates ``theta`` numerically around the mode of
each draw and group (adaptive quadrature; Liu and Pierce 1994, Biometrika
81:624), in these steps:

1. :class:`GroupIntegrand` holds the log integrand (likelihood times prior
   density) and its derivatives.
2. :func:`find_modes` scans the intercept axis for the two highest peaks and
   refines each with :func:`newton`.
3. :func:`node_rule` places the nodes, and :func:`integrate_around_mode` sums
   the integrand over them, for each mode. With ``rule="qmc"``,
   :func:`defensive_qmc` replaces this step.

:mod:`unwrap.group_integral.adaptive_jax` is the same algorithm in JAX, without
the Normal direction offset. General group effects
(mixtures, slopes on the direction) use :mod:`unwrap.group_integral.engine`.

Shapes: ``s`` draws, ``G`` groups, ``U`` units and ``d`` effects. A unit is
an observation, or a whole group summarized by its sums (see
:class:`GroupIntegrand`).
"""
from collections import namedtuple
from itertools import product

import numpy as np
from scipy.special import expit, gammaln, i0e, i1e, logsumexp

from unwrap.vonmises import log_i0

from .backend import LOG_2PI
from .normal_direction import normal_direction_integral

#: Largest concentration at which a node is evaluated (see
#: :meth:`GroupIntegrand.value`).
KAPPA_MAX = 1e8

#: Points of the scan for modes along the intercept, in prior SDs.
SCAN_SDS = np.linspace(-7.0, 7.0, 57)

#: A mode of the integrand for every draw and group: its position ``theta``
#: (s, G, d), and the eigenvalues ``lam`` (s, G, d) and eigenvectors ``V``
#: (s, G, d, d) of the precision (negative Hessian) there.
Mode = namedtuple("Mode", "theta lam V")

#: How the integrand is divided between its two modes, each (s, G): whether
#: there are two (``two``), the intercept at the valley between them
#: (``valley``) and the width of the smooth split there (``width``).
Split = namedtuple("Split", "two valley width")


# ---------------------------------------------------------------------------
# The integrand
# ---------------------------------------------------------------------------
def link_derivatives(kappa_link):
    """Function of the linear predictor ``x`` returning kappa and its first
    and second derivatives."""
    if kappa_link == "softplus":
        def f(x):
            s = expit(x)
            return np.logaddexp(0.0, x), s, s * (1.0 - s)
    elif kappa_link == "exp":
        def f(x):
            k = np.exp(np.minimum(x, 700.0))
            return k, k, k
    elif kappa_link == "identity":
        def f(x):
            return x, np.ones_like(x), np.zeros_like(x)
    elif callable(kappa_link):
        def f(x, h=1e-4):
            k, kp, km = kappa_link(x), kappa_link(x + h), kappa_link(x - h)
            return k, (kp - km) / (2 * h), (kp - 2 * k + km) / (h * h)
    else:
        raise ValueError(f"unknown kappa_link {kappa_link!r}")
    return f


def bessel_ratio(k):
    """A(k) = I1(k)/I0(k) and its derivative A'(k), for k >= 0."""
    A = i1e(k) / i0e(k)
    with np.errstate(divide="ignore", invalid="ignore"):
        dA = np.where(k > 1e-6, 1.0 - A / k - A * A, 0.5)
    return A, dA


def outer(a, b):
    """Outer product of the last axes of ``a`` and ``b``."""
    return a[..., :, None] * b[..., None, :]


class GroupIntegrand:
    """Log integrand of each draw's and group's integral over ``theta``.

    A unit ``u`` contributes ``k_u cos_u - n_u (log 2pi + log I0(k_u))`` with
    ``k_u = link(eta_u + X_u . theta)``. It is one observation
    (``cos_u = cos(y - mu)``, ``n_u = 1``), or a whole group with the sum of
    its cosines and its number of observations.

    Parameters
    ----------
    cos_u, sin_u : (s, U) cosine and sine of ``y - mu``, or their sums.
    n_u : (U,) number of observations in each unit.
    eta : (s, U) concentration linear predictor without the group's effects.
    X : (U, d) covariate of each effect (1 for an intercept).
    starts : (G,) index of each group's first unit; units are sorted by group.
    sd : (s, d) population SD of each effect.
    kappa_b : (s,) concentration of a von Mises direction offset, integrated
        in closed form, or None.
    link : see :func:`link_derivatives`.
    sigma_b : (s,) SD of a Normal direction offset, integrated over the
        circle, or None. Give at most one of it and ``kappa_b``.
    """

    def __init__(self, cos_u, sin_u, n_u, eta, X, starts, sd, kappa_b, link, sigma_b=None):
        self.cos_u, self.sin_u, self.n_u, self.eta = cos_u, sin_u, n_u, eta
        self.X, self.starts, self.sd = X, starts, sd
        self.kappa_b, self.sigma_b, self.link = kappa_b, sigma_b, link
        self.shape = (eta.shape[0], starts.size, X.shape[1])     # (s, G, d)
        self.group_of_unit = np.repeat(np.arange(starts.size),
                                       np.diff(np.r_[starts, eta.shape[1]]))
        self.XX = outer(X, X)                                    # (U, d, d)
        self.prior_precision = 1.0 / sd ** 2                     # (s, d)
        self.log_prior_norm = -0.5 * np.sum(np.log(2 * np.pi * sd ** 2), axis=1)

    def sum_units(self, a):
        """Sum ``a`` (s, U, ...) over the units of each group."""
        return np.add.reduceat(a, self.starts, axis=1)

    def linear_predictor(self, theta):
        return self.eta + np.einsum("sud,ud->su", theta[:, self.group_of_unit, :], self.X)

    def resultant(self, k):
        """Sums of ``k cos`` and ``k sin`` in each group."""
        return self.sum_units(k * self.cos_u), self.sum_units(k * self.sin_u)

    def value(self, theta):
        """Log integrand (s, G) at ``theta`` (s, G, d)."""
        k = self.link(self.linear_predictor(theta))[0]
        norm = -self.sum_units(self.n_u * (LOG_2PI + log_i0(k)))
        if self.sigma_b is not None:
            ll = norm + normal_direction_integral(*self.resultant(k), self.sigma_b[:, None])
        elif self.kappa_b is None:
            ll = norm + self.sum_units(k * self.cos_u)
        else:
            C, S = self.resultant(k)
            ll = (norm + log_i0(np.hypot(C + self.kappa_b[:, None], S))
                  - log_i0(self.kappa_b)[:, None])
        ll = (ll - 0.5 * np.sum(theta ** 2 * self.prior_precision[:, None, :], axis=2)
              + self.log_prior_norm[:, None])
        # With kappa beyond KAPPA_MAX the terms k cos(.) and log I0(k)
        # cancel to within rounding (about 2**-52 of k), so the sum is noise
        # that can come out hugely positive. The true log-likelihood there is
        # about -k * sum(1 - cos(.)), far below anything that matters, so such
        # nodes are dropped.
        too_big = self.sum_units((k > KAPPA_MAX).astype(float)) > 0
        return np.where(np.isfinite(ll) & ~too_big, ll, -np.inf)

    def derivatives(self, theta):
        """Gradient (s, G, d) and Hessian (s, G, d, d) of :meth:`value`."""
        g, H = self.likelihood_derivatives(*self.link(self.linear_predictor(theta)))
        prior_g = -theta * self.prior_precision[:, None, :]
        prior_H = -self.prior_precision[:, None, :, None] * np.eye(self.shape[2])
        g, H = g + prior_g, H + prior_H
        # Far from the mode the sums can overflow; fall back on the prior
        # there, so Newton's method steps back towards it.
        bad = ~(np.isfinite(g).all(axis=2) & np.isfinite(H).all(axis=(2, 3)))
        if bad.any():
            g = np.where(bad[..., None], prior_g, g)
            H = np.where(bad[..., None, None], prior_H, H)
        return g, H

    def likelihood_derivatives(self, k, k1, k2):
        """Gradient and Hessian of the log-likelihood, from kappa and its
        derivatives with respect to the linear predictor."""
        X, XX, n_u, total = self.X, self.XX, self.n_u, self.sum_units
        A, dA = bessel_ratio(k)
        if self.kappa_b is None and self.sigma_b is None:
            slope = self.cos_u - n_u * A
            g = total((slope * k1)[..., None] * X)
            H = total((slope * k2 - n_u * dA * k1 ** 2)[..., None, None] * XX)
            return g, H
        # With a direction offset, a function of the resultant (C, S) replaces
        # the sum of k cos: its integral over the offset.
        g = -total((n_u * A * k1)[..., None] * X)
        H = -total((n_u * (A * k2 + dA * k1 ** 2))[..., None, None] * XX)
        C, S = self.resultant(k)
        dC, dS = (total((k1 * a)[..., None] * X) for a in (self.cos_u, self.sin_u))
        d2C, d2S = (total((k2 * a)[..., None, None] * XX) for a in (self.cos_u, self.sin_u))
        if self.sigma_b is not None:
            _, by_C, by_S, by_CC, by_CS, by_SS = normal_direction_integral(
                C, S, self.sigma_b[:, None], moments=True)
            g = g + by_C[..., None] * dC + by_S[..., None] * dS
            H = (H + by_C[..., None, None] * d2C + by_S[..., None, None] * d2S
                 + by_CC[..., None, None] * outer(dC, dC) + by_SS[..., None, None] * outer(dS, dS)
                 + by_CS[..., None, None] * (outer(dC, dS) + outer(dS, dC)))
            return g, H
        C = C + self.kappa_b[:, None]
        R = np.maximum(np.hypot(C, S), 1e-300)      # the integral is log I0(R)
        dR = (C[..., None] * dC + S[..., None] * dS) / R[..., None]
        d2R = (outer(dC, dC) + C[..., None, None] * d2C + outer(dS, dS)
               + S[..., None, None] * d2S - outer(dR, dR)) / R[..., None, None]
        AR, dAR = bessel_ratio(R)
        g = g + AR[..., None] * dR
        H = H + dAR[..., None, None] * outer(dR, dR) + AR[..., None, None] * d2R
        return g, H


# ---------------------------------------------------------------------------
# Modes
# ---------------------------------------------------------------------------
def canonical_signs(V):
    """Flip eigenvector columns (..., d, d) so each one's largest component is positive."""
    i = np.argmax(np.abs(V), axis=-2)[..., None, :]
    return V * np.sign(np.take_along_axis(V, i, axis=-2) + 0.0)


def precision_eigen(H, floor):
    """Eigenvalues (at least ``floor``) and eigenvectors of ``-H``.

    Each eigenvector's sign is fixed, so the QMC points around the mode do not
    depend on the sign convention of the LAPACK build (or of the JAX backend).
    """
    lam, V = np.linalg.eigh(-H)
    return np.maximum(lam, floor[..., None]), canonical_signs(V)


def newton(integrand, theta, max_iter=60):
    """The :class:`Mode` of every draw and group by damped Newton steps from
    ``theta``: one whose step does not increase the integrand stays put and
    retries with a quarter of the step."""
    s, G, _ = integrand.shape
    floor = 1e-3 * np.min(integrand.prior_precision, axis=1)[:, None] * np.ones((1, G))
    longest = 4 * integrand.sd[:, None, :]             # trust region: 4 prior SDs
    f = integrand.value(theta)
    size = np.ones((s, G))
    active = np.ones((s, G), bool)
    for _ in range(max_iter):
        g, H = integrand.derivatives(theta)
        lam, V = precision_eigen(H, floor)
        step = np.einsum("sgij,sgj->sgi", V, np.einsum("sgji,sgj->sgi", V, g) / lam)
        step = np.clip(step, -longest, longest)
        active &= np.einsum("sgi,sgi->sg", g, step) > 1e-10
        if not active.any():
            break
        proposal = theta + np.where(active, size, 0.0)[..., None] * step
        f_new = integrand.value(proposal)
        ok = active & (f_new >= f - 1e-9 * (1 + np.abs(f)))
        theta = np.where(ok[..., None], proposal, theta)
        f = np.where(ok, f_new, f)
        size = np.where(ok, np.minimum(1.0, 2 * size), np.where(active, 0.25 * size, size))
        active &= size > 1e-12
    return Mode(theta, *precision_eigen(integrand.derivatives(theta)[1], floor))


def two_highest_peaks(scan):
    """Indices (s, G) of the highest and second-highest local maximum of
    ``scan`` (Z, s, G) along its first axis, and whether there is a second
    (its index repeats the first where there is not)."""
    peak = np.zeros_like(scan, bool)
    peak[1:-1] = (scan[1:-1] >= scan[:-2]) & (scan[1:-1] >= scan[2:])
    peak[0] = scan[0] >= scan[1]
    peak[-1] = scan[-1] >= scan[-2]
    ranked = np.where(peak, scan, -np.inf)
    first = np.argmax(ranked, axis=0)
    np.put_along_axis(ranked, first[None], -np.inf, axis=0)
    second = np.argmax(ranked, axis=0)
    has_second = np.isfinite(np.take_along_axis(ranked, second[None], axis=0)[0])
    return first, np.where(has_second, second, first), has_second


def find_modes(integrand):
    """The two highest modes of every draw and group, and their :class:`Split`.

    The integrand can have two modes along the first effect (the intercept):
    a group heading against its predicted direction is explained either by
    kappa -> 0 or, with a direction offset, by a high kappa about the flipped
    direction. A coarse scan along that axis finds the two highest peaks, and
    Newton's method refines each. Where there is only one, both are the same.
    """
    sd = integrand.sd[:, 0][:, None]

    def on_axis(intercept):
        """``theta`` with this intercept and every slope at 0."""
        theta = np.zeros(integrand.shape)
        theta[..., 0] = intercept
        return theta

    scan = np.stack([integrand.value(on_axis(sd * z)) for z in SCAN_SDS])
    first, second, has_second = two_highest_peaks(scan)
    modes = [newton(integrand, on_axis(sd * SCAN_SDS[i])) for i in (first, second)]

    i = np.arange(SCAN_SDS.size)[:, None, None]
    between = (i > np.minimum(first, second)) & (i < np.maximum(first, second))
    valley = sd * SCAN_SDS[np.argmin(np.where(between, scan, np.inf), axis=0)]
    a1, a2 = (mode.theta[..., 0] - valley for mode in modes)
    # Two distinct modes need a scan point between them, and Newton's method
    # must have kept them on either side of it.
    two = has_second & between.any(axis=0) & (a1 * a2 < 0)
    # The weight must be ~1 at each mode (each mode's nodes do not reach the
    # other's peak), so the split is sharp next to the distances to the
    # valley; the finer step of node_rule resolves it where the valley holds
    # mass.
    width = np.maximum(np.minimum(np.abs(a1), np.abs(a2)) / 20.0, 1e-12)
    return modes, Split(two, valley, width)


# ---------------------------------------------------------------------------
# Integration around the modes
# ---------------------------------------------------------------------------
def gauss_hermite(n_nodes):
    """Nodes and log weights for E[f(z)], z ~ Normal(0, 1)."""
    z, w = np.polynomial.hermite_e.hermegauss(int(n_nodes))
    return z, np.log(w) - 0.5 * np.log(2.0 * np.pi)


def sinh_rule(step, reach):
    """Nodes and log weights of the trapezoid rule on u = sinh(t), t = step * i,
    for the integral of f(u) du over |u| <= reach (weight step * cosh(t))."""
    n = int(np.ceil(np.arcsinh(reach) / step))
    t = step * np.arange(-n, n + 1)
    return np.sinh(t), np.log(step * np.cosh(t))


def node_rule(rule, mode, split, sd, *, n_nodes, step, reach):
    """Nodes and log weights along one axis, in units of the scale at the mode.

    One rule serves all draws and groups. Where any of them has two modes,
    the split between the modes varies on the scale of the distance between
    them, so the rule is finer.
    """
    two = split.two.any()
    if rule == "sinh":
        # Reach out to `reach` prior SDs (plus the mode) in every direction,
        # in units of the narrowest scale, so long tails are covered.
        r = float(np.max((reach * sd.max(axis=1)[:, None] + np.abs(mode.theta).max(axis=2))
                         * np.sqrt(mode.lam.max(axis=2))))
        return sinh_rule(step * (0.4 if two else 1.0), min(max(r, 4.0), 1e5))
    if rule == "gauss_hermite":
        z, log_w = gauss_hermite(n_nodes + (4 if two else 0))
        return z, log_w + 0.5 * z ** 2 + 0.5 * LOG_2PI
    raise ValueError(f"unknown rule {rule!r}")


def integrate_around_mode(integrand, mode, split, nodes, log_weights, *, first):
    """log of one mode's share (s, G) of the integral, on the grid of ``nodes``
    in every dimension.

    A smooth partition of unity splits the integrand between two modes:
    weight sigmoid(+-(valley - theta_0) / width), so each part stays smooth
    and the rule still converges. With a single mode, the ``first`` takes it
    all and the other nothing.
    """
    theta, lam, V = mode
    L = V / np.sqrt(lam)[..., None, :]                 # theta = mode + L u
    log_det_L = -0.5 * np.sum(np.log(lam), axis=2)
    side = np.where(theta[..., 0] < split.valley, 1.0, -1.0)
    terms = []
    for q in product(range(nodes.size), repeat=theta.shape[2]):
        q = list(q)
        node = theta + np.einsum("sgij,j->sgi", L, nodes[q])
        v = integrand.value(node) + float(np.sum(log_weights[q]))
        share = -np.logaddexp(0.0, -side * (split.valley - node[..., 0]) / split.width)
        terms.append(np.where(split.two, v + share, v if first else -np.inf))
    return log_det_L + logsumexp(np.stack(terms), axis=0)


def qmc_points(n_points, d, df, seed, n_modes):
    """Sobol points of :func:`defensive_qmc`: Student-t points ``(n, d)``
    for each mode (its own sequence) and standard normal prior points."""
    from scipy.stats import chi2, norm, qmc

    def sobol(dim, seed, log2_n):
        points = qmc.Sobol(dim, scramble=True, seed=seed).random_base2(log2_n)
        return np.clip(points, 1e-12, 1 - 1e-12)

    m = int(np.ceil(np.log2(max(int(n_points), 8))))
    m_t = m - int(np.ceil(np.log2(n_modes)))
    t_parts = []
    for i in range(n_modes):
        q = sobol(d + 1, seed + 2 + i, m_t)
        t_parts.append(norm.ppf(q[:, :d]) * np.sqrt(df / chi2.ppf(q[:, d], df))[:, None])
    return t_parts, norm.ppf(sobol(d, seed + 1, m - 2))


def defensive_qmc(integrand, modes, n_points, df=3.0, seed=0):
    """log of the group integral by defensive importance sampling.

    The proposal is a mixture of a Student-t (``df`` degrees of freedom) on
    each mode found by Newton's method and its curvature (split evenly when
    there are two modes), with ``n_points`` points (rounded up to a power of
    2), and the population (prior) distribution of the effects,
    ``N(0, diag(sd^2))``, with a quarter as many, so the prior's share of
    the mixture is 1/5. Each part (each mode's Student-t and the prior) is
    its own scrambled Sobol sequence (randomized quasi-Monte Carlo), shared
    by every draw and group: alternate points of one sequence are not each
    a balanced set (the even ones all fall in one half of the first
    coordinate), so a mode fed every other point would only be sampled on
    one side. The prior
    part keeps the estimate sound when the integrand has mass away from the
    mode found (a group whose likelihood favours a slope far in the prior's
    tail), and the mode-centred part keeps it precise when the likelihood is
    narrow (Hesterberg 1995, Technometrics 37:185; Owen and Zhou 2000, JASA
    95:135).
    """
    sd, (_, _, d) = integrand.sd, integrand.shape
    t_parts, z_prior = qmc_points(n_points, d, df, seed, len(modes))
    n_t, n_p = sum(t.shape[0] for t in t_parts), z_prior.shape[0]
    log_share_t, log_share_p = np.log(n_t / (n_t + n_p)), np.log(n_p / (n_t + n_p))
    log_t_const = gammaln((df + d) / 2) - gammaln(df / 2) - 0.5 * d * np.log(df * np.pi)
    log_prior_const = -0.5 * d * np.log(2 * np.pi) - np.sum(np.log(sd), axis=1)[:, None]

    def log_student_t(node, mode):
        to_unit = np.sqrt(mode.lam)[..., :, None] * np.swapaxes(mode.V, -1, -2)
        u = np.einsum("sgij,sgj->sgi", to_unit, node - mode.theta)
        log_det_L = -0.5 * np.sum(np.log(mode.lam), axis=2)
        return (log_t_const - 0.5 * (df + d) * np.log1p(np.sum(u ** 2, axis=-1) / df)
                - log_det_L)

    def log_weight(node):
        """Integrand over proposal density at ``node`` (s, G, d)."""
        log_prior = log_prior_const - 0.5 * np.sum((node / sd[:, None, :]) ** 2, axis=2)
        log_t = (logsumexp(np.stack([log_student_t(node, mode) for mode in modes]), axis=0)
                 - np.log(len(modes)))
        return integrand.value(node) - np.logaddexp(log_prior + log_share_p, log_t + log_share_t)

    terms = []
    for mode, points in zip(modes, t_parts):
        L = mode.V / np.sqrt(mode.lam)[..., None, :]     # theta = mode + L u
        terms += [log_weight(mode.theta + np.einsum("sgij,j->sgi", L, u)) for u in points]
    terms += [log_weight(np.broadcast_to((z * sd)[:, None, :], integrand.shape)) for z in z_prior]
    return logsumexp(np.stack(terms), axis=0) - np.log(n_t + n_p)


def adaptive_group_ll(cos_u, sin_u, n_u, eta, X, starts, sd, kappa_b, kappa_link, *, rule,
                      n_nodes, step, reach, n_qmc=1024, sigma_b=None):
    """log of the integral of exp(l_g(theta)) N(theta | 0, diag(sd^2)) for
    every draw and group, (s, G).

    The data arguments are those of :class:`GroupIntegrand`, with the link by
    name or as a function. ``rule`` is ``"sinh"``, a trapezoid rule on
    ``theta = mode + L sinh(t)`` with spacing ``step`` that reaches ``reach``
    prior SDs (any ``d``, used for one dimension); ``"gauss_hermite"``, with
    ``n_nodes`` nodes per dimension; or ``"qmc"``, defensive importance
    sampling with ``n_qmc`` points, whose cost does not grow with the
    dimension.
    """
    integrand = GroupIntegrand(cos_u, sin_u, n_u, eta, X, starts, sd, kappa_b,
                               link_derivatives(kappa_link), sigma_b)
    modes, split = find_modes(integrand)
    if rule == "qmc":
        return defensive_qmc(integrand, modes, n_qmc)
    shares = []
    for mode, first in zip(modes, (True, False)):
        nodes, log_weights = node_rule(rule, mode, split, sd, n_nodes=n_nodes, step=step,
                                       reach=reach)
        shares.append(integrate_around_mode(integrand, mode, split, nodes, log_weights,
                                            first=first))
    with np.errstate(invalid="ignore"):
        return np.logaddexp(*shares)
