"""The mixture's density, and the settings and summaries shared by the post-hoc code."""
import numpy as np

from unwrap.circular import vonmises_logpdf, wrap_pi as wrap_pm_pi

N_POINTS = 360        # population density / KDE evaluation grid
EPS = 1e-12
Z = 1.96
PERP_COMBINE = "avg"  # combine p(+/-pi/2) by averaging (log scale)
HDI_PROB = 0.90       # interval level for every summary in the figures
P_UNIFORM = 1.0 / (2.0 * np.pi)


def pointwise_hdi(samples, prob=HDI_PROB, axis=0):
    """Shortest interval holding ``prob`` of ``samples`` along ``axis``,
    computed independently at every other index (pointwise HDI bands).
    Returns ``(lower, upper)`` with ``axis`` removed."""
    x = np.sort(np.moveaxis(np.asarray(samples, float), axis, 0), axis=0)
    n = x.shape[0]
    k = int(np.ceil(prob * n))
    widths = x[k - 1:] - x[:n - k + 1]
    start = np.argmin(widths, axis=0)[None]
    lower = np.take_along_axis(x, start, axis=0)[0]
    upper = np.take_along_axis(x, start + k - 1, axis=0)[0]
    return lower, upper


def _norm_w(w):
    """Clip and renormalize mixture weights (guard numeric drift)."""
    w = np.asarray(w, float)
    w = np.clip(w, EPS, 1.0)
    return w / np.clip(w.sum(axis=-1, keepdims=True), EPS, None)


def _combine_perp(logp_L, logp_R):
    """Combine the perpendicular-direction log densities.

    ``PERP_COMBINE = "avg"``: log(0.5 p(pi/2) + 0.5 p(-pi/2)) on the log
    scale (``"sum"`` would keep the unnormalized total mass)."""
    if PERP_COMBINE == "sum":
        return np.logaddexp(logp_L, logp_R)
    elif PERP_COMBINE == "avg":
        return np.logaddexp(logp_L, logp_R) - np.log(2.0)
    else:
        raise ValueError("PERP_COMBINE must be 'avg' or 'sum'")


def _mixture_logpdf(theta, mu, kappa, w):
    """Mixture log-density at scalar `theta`.

    ``mu``, ``kappa``, ``w``: (S, I, 2) arrays (posterior draws, animals,
    components); returns log p(theta) of shape (S, I)."""
    mu = wrap_pm_pi(mu)
    kappa = np.asarray(kappa, float)
    w = _norm_w(w)
    logc0 = np.log(w[..., 0]) + vonmises_logpdf(theta, mu[..., 0], kappa[..., 0])
    logc1 = np.log(w[..., 1]) + vonmises_logpdf(theta, mu[..., 1], kappa[..., 1])
    return np.logaddexp(logc0, logc1)
