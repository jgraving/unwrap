"""Beetle model with a separate direction offset per beetle in each condition.

The treatment model (:func:`models.treatment_model`) gives each beetle a
light-off direction offset ``u_i ~ VonMises(0, k_1)`` and adds a light
response ``v_i ~ VonMises(0, k_Light)`` with the light on. Between-beetle
agreement (mean resultant length of the offsets) is then ``A(k_1)`` off and
``A(k_1) * A(k_Light)`` on, so the model can only make beetles *less* aligned
with the light on. Here each beetle instead has one offset per condition,
``u_off,i ~ VonMises(0, k_off)`` and ``u_on,i ~ VonMises(0, k_on)``, so the
agreement in each condition, ``A(k_off)`` and ``A(k_on)``, is free. The
concentration part and every prior are those of the treatment model.
"""
from __future__ import annotations

import bambi as bmb
import numpy as np
from scipy.special import logsumexp

from unwrap.bessel import log_i0
from unwrap.circular import A_of_kappa
from unwrap.link.bambi import LINKS
from unwrap.link.numpy import softplus

from .models import treatment_priors

#: Hyperparameters of the per-condition direction offsets.
KAPPA_OFF = "off|Individual_kappa"
KAPPA_ON = "on|Individual_kappa"


def with_condition_indicators(df):
    """``df`` with ``off = 1 - Light`` and ``on = Light`` columns."""
    out = df.copy()
    out["off"] = 1.0 - out["Light"].astype(float)
    out["on"] = out["Light"].astype(float)
    return out


def condition_offsets_model(df, *, offset_kappa_prior=None):
    """The treatment model with per-condition direction offsets.

    ``offset_kappa_prior`` (a ``bmb.Prior`` for the concentration of both
    offset populations) defaults to the treatment model's
    LogNormal(log 30, 0.5); pass another for a prior-sensitivity fit."""
    treat = treatment_priors()
    offsets = treat["1|Individual"]
    if offset_kappa_prior is not None:
        offsets = bmb.Prior("VonMises", mu=0, kappa=offset_kappa_prior)
    priors = {
        "Intercept": treat["Intercept"],
        "Light": treat["Light"],
        # Same population as the treatment model's offsets, one per condition.
        "off|Individual": offsets,
        "on|Individual": offsets,
        "kappa": treat["kappa"],
    }
    return bmb.Model(
        bmb.Formula(
            "HeadingRadians ~ Light + (0 + off|Individual) + (0 + on|Individual)",
            "kappa ~ Light + (1 + Light|Individual)",
        ),
        with_condition_indicators(df),
        family="vonmises",
        priors=priors,
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False,
        center_predictors=False,
        dropna=True,
    )


def between_agreement(idata):
    """Per-draw between-beetle agreement for a new beetle, shape (2, S):
    ``A(k_off)`` with the light off and ``A(k_on)`` with it on."""
    post = idata.posterior
    return np.stack([A_of_kappa(post[k].values.reshape(-1)) for k in (KAPPA_OFF, KAPPA_ON)])


def _gauss_hermite(n_nodes, dim):
    """Standard-normal Gauss-Hermite nodes (dim, Q) and log weights (Q,)."""
    z, w = np.polynomial.hermite_e.hermegauss(int(n_nodes))
    w = w / w.sum()
    grids = np.meshgrid(*([z] * dim), indexing="ij")
    weights = np.meshgrid(*([w] * dim), indexing="ij")
    nodes = np.stack([g.reshape(-1) for g in grids])
    logw = np.sum([np.log(v.reshape(-1)) for v in weights], axis=0)
    return nodes, logw


def _array_module(backend):
    """``(xp, log_i0, softplus, logsumexp)`` for ``"jax"`` (GPU when there is
    one, float64) or ``"numpy"``."""
    if backend == "jax":
        import jax
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        from jax.scipy.special import i0e, logsumexp as jlse
        return jnp, (lambda x: jnp.log(i0e(x)) + x), jax.nn.softplus, jlse
    return np, log_i0, softplus, logsumexp


def _default_backend():
    try:
        import jax  # noqa: F401
    except ImportError:
        return "numpy"
    return "jax"


def group_log_likelihood(y, groups, mu, eta, direction_blocks, concentration_effects,
                         *, n_nodes=48, chunk=2000, backend=None):
    """Each group's log-likelihood with its direction and concentration
    offsets integrated out. Returns ``(ll, labels)``, ``ll`` (S, groups).

    ``direction_blocks`` lists ``(kappa, mask)``: a von Mises offset with
    concentration ``kappa`` (S,) that acts on the observations in ``mask``
    (n,). The masks must not overlap. Given the concentration offsets, each
    block's offset integrates in closed form:
    ``int prod_j VM(y_j | mu_j + u, k_j) VM(u | 0, k) du
    = I0(|k + sum_j k_j e^{i(y_j - mu_j)}|) / (I0(k) prod_j 2 pi I0(k_j))``.
    ``concentration_effects`` lists ``(sigma, x)``: Normal offsets
    ``a ~ Normal(0, sigma)`` added to ``eta`` as ``a * x_j``, integrated by
    tensor Gauss-Hermite quadrature with ``n_nodes`` per dimension.
    ``mu`` and ``eta`` are (S, n) population predictors. ``backend`` is
    ``"jax"`` (default when installed; uses a GPU if present) or ``"numpy"``;
    draws are processed ``chunk`` at a time.
    """
    xp, li0, sp, lse = _array_module(backend or _default_backend())
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    labels = np.unique(groups)
    masks = [np.asarray(m, bool) for _, m in direction_blocks]
    if np.any(np.sum(masks, axis=0) > 1):
        raise ValueError("direction blocks overlap")
    nodes, logw = _gauss_hermite(n_nodes, len(concentration_effects))
    mu, eta = np.asarray(mu, float), np.asarray(eta, float)
    S = mu.shape[0]
    kbs = [np.asarray(kb, float) for kb, _ in direction_blocks]
    sigmas = [np.asarray(sig, float) for sig, _ in concentration_effects]
    xs = [np.asarray(x, float) for _, x in concentration_effects]
    log2pi = float(np.log(2 * np.pi))

    def one(rows, s):
        # (s, Q, n_g): concentration predictor at every node
        e = xp.asarray(eta[s][:, None, rows])
        for sig, x, z in zip(sigmas, xs, nodes):
            e = e + xp.asarray(sig[s])[:, None, None] * xp.asarray(z)[None, :, None] \
                * xp.asarray(x[rows])[None, None, :]
        k = sp(e)
        d = xp.asarray((y[rows] - mu[s][:, rows])[:, None, :])
        total = 0.0
        for kb, m in zip(kbs, masks):
            sel = np.flatnonzero(m[rows])
            if sel.size == 0:
                continue
            kk, dd = k[..., sel], d[..., sel]
            kb_s = xp.asarray(kb[s])[:, None]
            C = kb_s + xp.sum(kk * xp.cos(dd), axis=-1)
            Sn = xp.sum(kk * xp.sin(dd), axis=-1)
            total = total + (li0(xp.sqrt(C * C + Sn * Sn)) - li0(kb_s)
                             - xp.sum(log2pi + li0(kk), axis=-1))
        return np.asarray(lse(total + xp.asarray(logw)[None, :], axis=1))

    out = np.empty((S, labels.size))
    for g, lab in enumerate(labels):
        rows = np.flatnonzero(groups == lab)
        for s0 in range(0, S, chunk):
            s = slice(s0, min(S, s0 + chunk))
            out[s, g] = one(rows, s)
    return out, labels


def _flat(idata, name):
    return idata.posterior[name].transpose("chain", "draw").values.reshape(-1)


def condition_offsets_group_ll(idata, df, **kw):
    """Group log-likelihood of :func:`condition_offsets_model`."""
    y = df["HeadingRadians"].to_numpy(float)
    x = df["Light"].to_numpy(float)
    mu = _flat(idata, "Intercept")[:, None] + _flat(idata, "Light")[:, None] * x[None, :]
    eta = (_flat(idata, "kappa_Intercept")[:, None]
           + _flat(idata, "kappa_Light")[:, None] * x[None, :])
    return group_log_likelihood(
        y, df["Individual"].astype(str).to_numpy(), mu, eta,
        direction_blocks=[(_flat(idata, KAPPA_OFF), x == 0), (_flat(idata, KAPPA_ON), x == 1)],
        concentration_effects=[(_flat(idata, "kappa_1|Individual_sigma"), np.ones_like(x)),
                               (_flat(idata, "kappa_Light|Individual_sigma"), x)],
        **kw)


def baseline_group_ll(idata, df, **kw):
    """The same integral for :func:`models.baseline_model`, to check
    :func:`group_log_likelihood` against ``posthoc.loio_baseline``."""
    y = df["HeadingRadians"].to_numpy(float)
    n = y.size
    S = _flat(idata, "Intercept").size
    return group_log_likelihood(
        y, df["Individual"].astype(str).to_numpy(),
        np.broadcast_to(_flat(idata, "Intercept")[:, None], (S, n)),
        np.broadcast_to(_flat(idata, "kappa_Intercept")[:, None], (S, n)),
        direction_blocks=[(_flat(idata, "1|Individual_kappa"), np.ones(n, bool))],
        concentration_effects=[(_flat(idata, "kappa_1|Individual_sigma"), np.ones(n))],
        **kw)
