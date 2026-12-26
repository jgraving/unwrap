"""A Normal direction effect, integrated over the circle.

For a group whose headings enter through ``C = sum k cos(y - mu)`` and
``S = sum k sin(y - mu)``, a direction effect ``b ~ Normal(0, sd)`` gives

    log int exp(C cos b + S sin b) Normal(b | 0, sd) db .

The likelihood repeats every turn, so this is an integral over one turn with
the wrapped Normal density. It is a smooth function on the circle, and a sum
over equally spaced angles converges geometrically once their spacing is below
the width of the integrand, ``1 / sqrt(R + 1 / sd^2)`` with ``R = |(C, S)|``.
"""
from __future__ import annotations

import numpy as np
from scipy.special import i0e, i1e, logsumexp

LOG_2PI = np.log(2 * np.pi)
#: A Normal this wide is uniform on the circle to double precision.
WIDEST = 10.0
#: Most values held at a time.
BLOCK = 2_000_000


def wrapped_normal_logpdf(b, sd):
    """Log density of ``Normal(0, sd)`` wrapped onto the circle, for ``b`` in
    ``[-pi, pi]``."""
    b, sd = np.broadcast_arrays(np.asarray(b, float), np.minimum(sd, WIDEST))
    turns = int(np.ceil(10 * sd.max(initial=0.0) / (2 * np.pi)))
    out = np.full(b.shape, -np.inf)
    for turn in range(-turns, turns + 1):
        out = np.logaddexp(out, -0.5 * ((b + 2 * np.pi * turn) / sd) ** 2)
    return out - np.log(sd) - 0.5 * LOG_2PI


def normal_direction_integral(C, S, sd, moments=False):
    """The log integral above for arrays ``C`` and ``S`` and an ``sd`` that
    broadcasts to them; -inf where ``C`` or ``S`` is not finite.

    With ``moments`` also its derivatives by ``C`` and ``S``: the means of
    ``cos b`` and ``sin b`` and their variances and covariance under the
    integrand, ``(cos, sin, cos_cos, cos_sin, sin_sin)``.
    """
    C, S, sd = np.broadcast_arrays(np.asarray(C, float), np.asarray(S, float),
                                   np.minimum(sd, WIDEST))
    shape = C.shape
    C, S, sd = C.ravel(), S.ravel(), sd.ravel()
    value = np.full(C.size, -np.inf)
    first_second = np.full((5, C.size), np.nan)

    with np.errstate(over="ignore", invalid="ignore"):
        R = np.hypot(C, S)
        pull = R * sd ** 2
        # With a likelihood this narrow next to the population, the integral is
        # a convolution of two Normals, to about 1e-5.
        narrow = np.isfinite(R) & (R > 2e4) & (R / (1 + pull) ** 4 < 2.5e-7)
    if narrow.any():
        c, s, r = C[narrow], S[narrow], R[narrow]
        peak = np.arctan2(s, c)
        value[narrow] = (r + np.log(i0e(r)) + LOG_2PI
                         + wrapped_normal_logpdf(peak, np.sqrt(sd[narrow] ** 2 + 1 / r)))
        length = i1e(r) / i0e(r)
        along, across = 1 - length / r - length ** 2, length / r
        x, y = c / r, s / r
        first_second[:, narrow] = (length * x, length * y, along * x * x + across * y * y,
                                   (along - across) * x * y, along * y * y + across * x * x)

    # The peak lies between 0 and pull / (1 + pull) of the way to the headings,
    # and the integrand is narrower than the population around it.
    grid = np.flatnonzero(np.isfinite(R) & ~narrow)
    half = np.minimum(np.pi, 10 * sd + np.pi * pull / (1 + pull))
    n_angles = 2 * half[grid] * np.sqrt(R[grid] + 1 / sd[grid] ** 2) + 1
    size = np.maximum(np.ceil(np.log2(n_angles)), 5).astype(int)
    for power in np.unique(size):
        n = 2 ** int(power)
        cells = grid[size == power]
        steps = 2 * (np.arange(n) + 0.5) / n - 1
        for rows in np.array_split(cells, -(-cells.size * n // BLOCK)):
            b = half[rows, None] * steps
            cos_b, sin_b = np.cos(b), np.sin(b)
            h = (C[rows, None] * cos_b + S[rows, None] * sin_b
                 + wrapped_normal_logpdf(b, sd[rows, None]))
            total = logsumexp(h, axis=1)
            value[rows] = total + np.log(2 * half[rows] / n)
            if moments:
                p = np.exp(h - total[:, None])
                x, y = (p * cos_b).sum(1), (p * sin_b).sum(1)
                dx, dy = cos_b - x[:, None], sin_b - y[:, None]
                first_second[:, rows] = (x, y, (p * dx * dx).sum(1), (p * dx * dy).sum(1),
                                         (p * dy * dy).sum(1))
    value = value.reshape(shape)
    return (value, *first_second.reshape(5, *shape)) if moments else value
