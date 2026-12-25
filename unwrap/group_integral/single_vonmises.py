"""Group log-likelihoods for one von Mises component.

:func:`single_vonmises_log_likelihood` covers a direction offset with a
concentration intercept and slopes, the models with a (partly) closed form.
It sorts the headings by group, then takes the draws in chunks and integrates
the concentration effects with the adaptive rule
(:mod:`unwrap.group_integral.adaptive`, or its JAX version) or on a fixed grid
over their prior (:func:`prior_grid_group_ll`).
"""
from itertools import product
import warnings

import numpy as np
from scipy.special import logsumexp

from unwrap.vonmises import log_i0

from .adaptive import adaptive_group_ll, gauss_hermite
from .backend import LOG_2PI
from .effects import per_draw
from .normal_direction import normal_direction_integral


def inverse_link(kappa_link):
    """The function from the linear predictor to kappa."""
    links = {"softplus": lambda x: np.logaddexp(0.0, x), "exp": np.exp, "identity": lambda x: x}
    if callable(kappa_link):
        return kappa_link
    if kappa_link not in links:
        raise ValueError(f"unknown kappa_link {kappa_link!r}")
    return links[kappa_link]


class GroupedHeadings:
    """Headings sorted by group, with their predictors.

    When every predictor is constant within each group (group-level
    covariates only; equal to 1e-12, to allow for rounding in how they were
    computed), a group's likelihood depends on its headings only through
    their number and the sums of their cosines and sines. The *units* are
    then the groups, otherwise the headings.
    """

    def __init__(self, y, group, mu, eta, slope_covariates):
        y = np.asarray(y, float).reshape(-1)
        self.n = y.size
        self.labels, codes = np.unique(np.asarray(group).reshape(-1), return_inverse=True)
        if codes.size != self.n:
            raise ValueError("group must have one label per observation")
        self.order = np.argsort(codes, kind="stable")
        self.starts = np.r_[0, np.flatnonzero(np.diff(codes[self.order])) + 1]
        self.y = y[self.order]
        self.mu = self.sorted_predictor(mu, "mu")
        self.eta = self.sorted_predictor(eta, "eta")
        self.n_draws = max(self.mu.shape[0], self.eta.shape[0])
        for a, name in ((self.mu, "mu"), (self.eta, "eta")):
            if a.shape[0] not in (1, self.n_draws):
                raise ValueError(f"{name} has {a.shape[0]} draws, expected {self.n_draws}")
        self.slopes = [self.sorted_covariate(x) for x in slope_covariates]
        self.n_u = np.ones(self.n)
        self.by_group = not self.slopes and all(self.constant_within_groups(a)
                                                for a in (self.mu, self.eta))
        if self.by_group:
            self.reduce_to_groups()

    def sorted_predictor(self, a, name):
        a = np.asarray(a, float)
        if a.ndim == 1:
            a = a[None, :]
        if a.ndim != 2 or a.shape[1] not in (1, self.n):
            raise ValueError(f"{name} must have shape (S, n), (S, 1) or (n,)")
        return a if a.shape[1] == 1 else a[:, self.order]

    def sorted_covariate(self, x):
        x = np.asarray(x, float).reshape(-1)
        if x.size != self.n:
            raise ValueError("each slope covariate needs one value per observation")
        return x[self.order]

    def constant_within_groups(self, a):
        first = np.repeat(self.starts, np.diff(np.r_[self.starts, self.n]))
        return a.shape[1] == 1 or np.allclose(a, a[:, first], rtol=1e-12, atol=1e-12)

    def reduce_to_groups(self):
        self.n_u = np.diff(np.r_[self.starts, self.n]).astype(float)
        self.sum_cos = np.add.reduceat(np.cos(self.y), self.starts)
        self.sum_sin = np.add.reduceat(np.sin(self.y), self.starts)
        self.mu, self.eta = (a if a.shape[1] == 1 else a[:, self.starts]
                             for a in (self.mu, self.eta))
        self.starts = np.arange(self.labels.size)

    def design(self, intercept):
        """(units, d) covariates of the concentration effects."""
        columns = ([np.ones(self.n_u.size)] if intercept else []) + self.slopes
        return np.stack(columns, axis=1) if columns else np.zeros((self.n_u.size, 0))

    def chunk(self, draws):
        """``cos_u``, ``sin_u`` and ``eta`` of the units, (s, units), for a
        slice of draws (see :class:`~unwrap.group_integral.adaptive.GroupIntegrand`)."""
        shape = (draws.stop - draws.start, self.n_u.size)
        mu, eta = (np.broadcast_to(a[draws] if a.shape[0] > 1 else a, shape)
                   for a in (self.mu, self.eta))
        if self.by_group:
            cos, sin = np.cos(mu), np.sin(mu)
            return (self.sum_cos * cos + self.sum_sin * sin,
                    self.sum_sin * cos - self.sum_cos * sin, eta)
        residual = self.y[None, :] - mu
        return np.cos(residual), np.sin(residual), eta


def prior_grid_group_ll(cos_u, sin_u, n_u, eta, X, starts, sd, kappa_b, sigma_b, link, n_nodes):
    """log-likelihood (s, G) by Gauss-Hermite nodes spread over the prior of
    the concentration effects.

    The arguments are those of
    :class:`~unwrap.group_integral.adaptive.GroupIntegrand`. Without
    concentration effects there is a single node.
    """
    z, log_w = gauss_hermite(n_nodes)
    d = X.shape[1]
    terms = []
    for q in product(range(z.size), repeat=d):
        x = eta
        for j in range(d):
            x = x + (sd[:, j] * z[q[j]])[:, None] * X[:, j]
        k = link(x)
        C = np.add.reduceat(k * cos_u, starts, axis=1)
        S = np.add.reduceat(k * sin_u, starts, axis=1)
        ll = -np.add.reduceat(n_u * (LOG_2PI + log_i0(k)), starts, axis=1)
        if kappa_b is not None:
            k0 = kappa_b[:, None]
            ll = ll + log_i0(np.hypot(C + k0, S)) - log_i0(k0)
        elif sigma_b is not None:
            ll = ll + normal_direction_integral(C, S, sigma_b[:, None])
        else:
            ll = ll + C
        terms.append(ll + np.sum(log_w[list(q)]))
    return logsumexp(np.stack(terms), axis=0)


def choose_adaptive(backend, kappa_link, float32):
    """The adaptive rule of ``backend``: JAX, or NumPy (with a warning) when
    JAX is missing or the link is a callable."""
    if backend == "numpy":
        return adaptive_group_ll
    if not isinstance(kappa_link, str):
        warnings.warn("backend='jax' needs kappa_link by name; using NumPy", stacklevel=4)
        return adaptive_group_ll
    try:
        from .adaptive_jax import adaptive_group_ll as adaptive_group_ll_jax
    except ImportError:
        warnings.warn("backend='jax' needs JAX (pip install 'unwrap-circular[jax]'); using NumPy",
                      stacklevel=4)
        return adaptive_group_ll

    def adaptive_jax(*args, **kwargs):
        return adaptive_group_ll_jax(
            *args, dtype="float32" if float32 else "float64", **kwargs)

    return adaptive_jax


def single_vonmises_log_likelihood(y, group, mu, eta, *, direction_kappa, direction_sigma,
                                   concentration_sigma, concentration_slopes, kappa_link,
                                   method, rule, n_nodes, step, reach, n_qmc, chunk, backend,
                                   float32):
    """``(ll, labels, info)`` for :func:`unwrap.loo.group_marginal_log_likelihood`,
    which describes the arguments."""
    if method not in ("adaptive", "gauss_hermite"):
        raise ValueError(f"unknown method {method!r}")
    if backend not in ("numpy", "jax"):
        raise ValueError(f"unknown backend {backend!r}")
    link = inverse_link(kappa_link)
    slopes = list(concentration_slopes or ())
    data = GroupedHeadings(y, group, mu, eta, [x for _, x in slopes])
    S = data.n_draws
    kappa_b = per_draw(direction_kappa, S, "direction_kappa")
    sigma_b = per_draw(direction_sigma, S, "direction_sigma")
    sds = [] if concentration_sigma is None else [
        per_draw(concentration_sigma, S, "concentration_sigma")]
    sds += [per_draw(sd, S, "concentration slope sigma") for sd, _ in slopes]
    sd = np.stack(sds, axis=1) if sds else np.zeros((S, 0))
    X = data.design(intercept=concentration_sigma is not None)

    adaptive = method == "adaptive" and bool(sds)
    if adaptive:
        # Only the NumPy rule integrates a Normal direction offset.
        adaptive_ll = (choose_adaptive(backend, kappa_link, float32) if sigma_b is None
                       else adaptive_group_ll)
        rule = rule or ("sinh" if len(sds) == 1 else "gauss_hermite")

    def of_chunk(value, draws):
        return None if value is None else value[draws]

    ll = np.empty((S, data.labels.size))
    for start in range(0, S, int(chunk)):
        draws = slice(start, min(S, start + int(chunk)))
        cos_u, sin_u, eta_u = data.chunk(draws)
        units = (cos_u, sin_u, data.n_u, eta_u, X, data.starts, sd[draws],
                 of_chunk(kappa_b, draws))
        if adaptive:
            normal_direction = {} if sigma_b is None else {"sigma_b": sigma_b[draws]}
            ll[draws] = adaptive_ll(*units, kappa_link, rule=rule, n_nodes=n_nodes, step=step,
                                    reach=reach, n_qmc=n_qmc, **normal_direction)
        else:
            ll[draws] = prior_grid_group_ll(*units, of_chunk(sigma_b, draws), link, n_nodes)
    return ll, data.labels, {"rule": "adaptive" if adaptive else method}
