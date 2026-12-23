"""Post-hoc computations for the beetle light-pollution notebook.

The model-structure helpers (each beetle's direction per condition, the
between-beetle agreement), the supplemental posterior-predictive check
(bootstrap data vs posterior model statistics, with a cross-check of the
graph response parameters against the log-likelihood bambi stored during
fitting) and leave-one-beetle-out (LOIO) ELPD. The notebook calls these
functions as one-liners; figure construction is in ``plots.py``.
"""

import re

import numpy as np
import pandas as pd
import pymc as pm
from scipy.stats import circmean
from scipy.stats import vonmises

from unwrap.bessel import inverse_bessel_ratio
from unwrap.circular import (
    A_of_kappa,
    circular_summary,
    bootstrap_track_condition as bootstrap_individual_condition,
    circ_mod,
    circular_mean as circ_mean,
    linear_hdi,
    resultant_length_angles,
    stack_posterior_1d as _stack_1d,
    vonmises_logpdf,
)
from unwrap.inference import (
    GroupLOO,
    compare_group_loo,
    graph_free_rvs,
    graph_response_params,
    group_marginal_log_likelihood,
    loo_group_marginal,
    loo_pointwise,
)
from scipy.special import logsumexp

from unwrap.bessel import log_i0
from unwrap.link.numpy import circular_modulo, softplus


# ---------------------------------------------------------------------------
# Circular-statistics helpers.
# ---------------------------------------------------------------------------
def natural_sort_key(s):
    return [int(text) if text.isdigit() else text.lower() for text in re.split('([0-9]+)', str(s))]


def circ_hdi_centered(samples, prob=0.95):
    a = np.asarray(samples, float)
    if a.size == 0: return np.nan, np.nan, np.nan
    m = circ_mean(a)
    d = circ_mod(a - m)
    lo_d, hi_d = linear_hdi(d, prob)
    lo = float(circ_mod(m + lo_d))
    hi = float(circ_mod(m + hi_d))
    return m, lo, hi


# ---------------------------------------------------------------------------
# Per-beetle direction offsets, for either parameterisation of the light model.
# ---------------------------------------------------------------------------
#: Concentrations of the per-condition direction offsets (treatment model).
#: Treatment model names (models.treatment_model): each beetle's light-off
#: direction, the light-on population direction, the light-on offsets and
#: their concentration.
OFF_DIRECTIONS = "off:Individual"
ON_DIRECTION = "on"
ON_OFFSETS = "on|Individual"
KAPPA_ON = "on|Individual_kappa"


KAPPA_OFF = "off|Individual_kappa"


def free_light_off(post):
    """True for the treatment model (a free light-off direction per beetle,
    light-on offsets pooled)."""
    return OFF_DIRECTIONS in post


def pooled_light_off(post):
    """True for :func:`models.pooled_offsets_model` (an offset per beetle and
    condition around each condition's population direction)."""
    return "off|Individual" in post and not free_light_off(post)


def _beetle_values(post, name):
    """``post[name]`` as (chain, draw, beetle)."""
    da = post[name]
    dim = [d for d in da.dims if d not in ("chain", "draw")][0]
    return da.transpose("chain", "draw", dim).values


def _fixed(post, name):
    return post[name].transpose("chain", "draw").values


def population_directions(post):
    """The population mean direction with the light off and on, (chain, draw)
    each. With the treatment model the light-off population is circular
    uniform, with no mean direction, and the first entry is ``None``."""
    if free_light_off(post):
        return None, circular_modulo(_fixed(post, ON_DIRECTION))
    a = _fixed(post, "Intercept")
    return circular_modulo(a), circular_modulo(a + _fixed(post, "Light"))  # pooled, additive


def beetle_directions(post):
    """Each fitted beetle's mean direction with the light off and on, two
    (chain, draw, beetle) arrays."""
    if free_light_off(post):
        off = _beetle_values(post, OFF_DIRECTIONS)
        on = _fixed(post, ON_DIRECTION)[..., None] + _beetle_values(post, ON_OFFSETS)
        return circular_modulo(off), circular_modulo(on)
    a, b = _fixed(post, "Intercept")[..., None], _fixed(post, "Light")[..., None]
    if pooled_light_off(post):
        return (circular_modulo(a + _beetle_values(post, "off|Individual")),
                circular_modulo(a + b + _beetle_values(post, ON_OFFSETS)))
    base = _beetle_values(post, "1|Individual")
    return (circular_modulo(a + base),
            circular_modulo(a + b + base + _beetle_values(post, "Light|Individual")))


def between_agreement(post):
    """Agreement among the fitted beetles in each condition, per draw, shape
    (2, S): the resultant length of their mean directions. It summarises
    these ten beetles only (an observed-sample estimand)."""
    off, on = beetle_directions(post)
    n = off.shape[-1]
    return np.stack([resultant_length_angles(off.reshape(-1, n), axis=1),
                     resultant_length_angles(on.reshape(-1, n), axis=1)])


def fitted_beetle_density(post, theta, *, n_draws=1000):
    """The heading density averaged over the fitted beetles, each with its
    own direction and concentration, at bearings ``theta``, for ``n_draws``
    evenly spaced posterior draws: shape (2, n_draws, len(theta)), light off
    and on. A summary of these beetles (as :func:`between_agreement`)."""
    from scipy.stats import vonmises as _vm

    S = post.sizes["chain"] * post.sizes["draw"]
    idx = np.linspace(0, S - 1, min(n_draws, S)).round().astype(int)
    mu = [d.reshape(S, -1)[idx] for d in beetle_directions(post)]
    a0 = _fixed(post, "kappa_Intercept").reshape(-1)[idx, None]
    a1 = _fixed(post, "kappa_Light").reshape(-1)[idx, None]
    o0 = _beetle_values(post, "kappa_1|Individual").reshape(S, -1)[idx]
    o1 = _beetle_values(post, "kappa_Light|Individual").reshape(S, -1)[idx]
    kappa = [softplus(a0 + o0), softplus(a0 + a1 + o0 + o1)]
    out = np.empty((2, idx.size, theta.size))
    for c in range(2):
        for s in range(idx.size):
            out[c, s] = _vm.pdf(theta[:, None], kappa[c][s][None, :],
                                loc=mu[c][s][None, :]).mean(axis=1)
    return out


def new_beetle_density(post, theta, *, n_draws=1000, n_beetles=200, seed=20261220):
    """The predictive heading density of a new beetle at bearings ``theta``:
    per posterior draw, the average over ``n_beetles`` simulated beetles of
    their von Mises densities, with concentration offsets drawn from their
    fitted Normal distributions and direction offsets from each condition's
    population of directions. With no light-off population direction (the
    treatment model) a new beetle's light-off direction is circular uniform,
    so its density is exactly ``1 / (2 pi)``. Shape (2, n_draws, len(theta))."""
    from scipy.stats import vonmises as _vm

    rng = np.random.default_rng(seed)
    S = post.sizes["chain"] * post.sizes["draw"]
    idx = np.linspace(0, S - 1, min(n_draws, S)).round().astype(int)

    def fixed(name):
        return _fixed(post, name).reshape(-1)[idx]

    z0 = rng.standard_normal((idx.size, n_beetles)) * fixed("kappa_1|Individual_sigma")[:, None]
    z1 = rng.standard_normal((idx.size, n_beetles)) * fixed("kappa_Light|Individual_sigma")[:, None]
    a0, a1 = fixed("kappa_Intercept")[:, None], fixed("kappa_Light")[:, None]
    kappa = [softplus(a0 + z0), softplus(a0 + a1 + z0 + z1)]
    population = population_directions(post)
    out = np.empty((2, idx.size, theta.size))
    for c in range(2):
        if population[c] is None:
            out[c] = 1 / (2 * np.pi)
            continue
        centre = population[c].reshape(-1)[idx]
        if not (free_light_off(post) or pooled_light_off(post)):
            raise ValueError("new_beetle_density needs the treatment or pooled model")
        k_mu = _fixed(post, KAPPA_OFF if c == 0 else KAPPA_ON).reshape(-1)[idx]
        mu = centre[:, None] + _vm.rvs(k_mu[:, None], size=(idx.size, n_beetles),
                                       random_state=rng)
        for s in range(idx.size):
            out[c, s] = _vm.pdf(theta[:, None], kappa[c][s][None, :],
                                loc=mu[s][None, :]).mean(axis=1)
    return out


def population_agreement(post):
    """Agreement among a population of beetles, per draw: the mean resultant
    length ``A(kappa)`` of each condition's population of directions, the
    agreement a new beetle shares with it. A list (off, on) of (S,) arrays,
    zero with the light off under the treatment model (no shared light-off
    direction, so a new beetle agrees with none), ``None`` with the light on
    under the additive model (its light-on directions are a
    sum of two offsets)."""
    if free_light_off(post):
        a_on = A_of_kappa(_fixed(post, KAPPA_ON).reshape(-1))
        return [np.zeros_like(a_on), a_on]
    if pooled_light_off(post):
        return [A_of_kappa(_fixed(post, name).reshape(-1)) for name in (KAPPA_OFF, KAPPA_ON)]
    return [A_of_kappa(_fixed(post, "1|Individual_kappa").reshape(-1)), None]


# ---------------------------------------------------------------------------
# PyMC-graph evaluation helpers for the non-centered fit.
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Section 3: supplemental PPC statistics (bootstrap data vs posterior model).
# ---------------------------------------------------------------------------
def hierarchical_bootstrap_group(df, indivs, B=1500, seed=123):
    rng = np.random.default_rng(seed)
    nT = len(indivs)
    pre, post = {}, {}
    for t in indivs:
        y_off = df.loc[(df["Individual"] == t) & (df["Light"] == 0), "HeadingRadians"].dropna().to_numpy(float)
        y_on  = df.loc[(df["Individual"] == t) & (df["Light"] == 1), "HeadingRadians"].dropna().to_numpy(float)
        pre[t]  = np.exp(1j * y_off) if y_off.size else None
        post[t] = np.exp(1j * y_on)  if y_on.size  else None

    mu_off_s, mu_on_s = np.empty(B, float), np.empty(B, float)
    R_off_s, R_on_s   = np.empty(B, float), np.empty(B, float)

    for b in range(B):
        samp_indivs = rng.choice(indivs, size=nT, replace=True)
        u_off, u_on = [], []
        for t in samp_indivs:
            for d, u_list in [(pre[t], u_off), (post[t], u_on)]:
                if d is not None:
                    idx = rng.integers(0, d.size, size=d.size)
                    zbar = d[idx].mean()
                    if np.abs(zbar) > 0: u_list.append(zbar / np.abs(zbar))

        for s_arr, r_arr, u_list in [(mu_off_s, R_off_s, u_off), (mu_on_s, R_on_s, u_on)]:
            if len(u_list) > 0:
                zG = np.mean(u_list)
                s_arr[b], r_arr[b] = circ_mod(np.angle(zG)), np.abs(zG)
            else:
                s_arr[b], r_arr[b] = np.nan, np.nan

    return {"mu_off": mu_off_s, "mu_on": mu_on_s, "R_off": R_off_s, "R_on": R_on_s}


def ppc_bootstrap_stats(idata_treat, model_treat, df, *, verbose=True):
    """Bootstrap (data) vs posterior (model) PPC statistics for the
    treatment fit: the nonparametric hierarchical group bootstrap, the
    within-condition per-individual bootstraps, and the per-draw per-group
    directions and concentrations from the posterior (graph response
    parameters, cross-checked against the stored log-likelihood).

    Returns a dict of every array ``plots.plot_ppc`` needs. The
    original cell also computed 95% HDI tables (``mu_tbl``/``R_tbl``) that
    were never displayed or used - the figure recomputes them - so they are
    not returned here.
    """
    # ----------------------------
    # Data Processing
    # ----------------------------
    # df = df_blocks.copy()  # Commented out per request
    df = df.copy()
    df["Individual"] = df["Individual"].astype(str).str.replace(r"^observation088-", "", regex=True)
    # Natural sort individuals (1, 2, ..., 10)
    indivs = sorted(df["Individual"].unique(), key=natural_sort_key)
    nT = len(indivs)

    # ----------------------------
    # Bootstrap routines
    # ----------------------------
    bootG = hierarchical_bootstrap_group(df, indivs, B=2000, seed=123)
    boot_mu_off, boot_mu_on, boot_R_off, boot_R_on = {}, {}, {}, {}

    for j, t in enumerate(indivs):
        y_off = df.loc[(df["Individual"] == t) & (df["Light"] == 0), "HeadingRadians"].dropna().to_numpy(float)
        y_on  = df.loc[(df["Individual"] == t) & (df["Light"] == 1), "HeadingRadians"].dropna().to_numpy(float)

        m_b, r_b = bootstrap_individual_condition(y_off, B=1500, seed=1000 + j)
        boot_mu_off[t], boot_R_off[t] = m_b, r_b
        m_b, r_b = bootstrap_individual_condition(y_on,  B=1500, seed=2000 + j)
        boot_mu_on[t], boot_R_on[t] = m_b, r_b

    # ----------------------------
    # Posterior Stats (idata_treat and model_treat)
    # ----------------------------

    # Bambi >= 0.22 applies each component's actual link here
    # (bambinos/bambi#1085); graph_response_params wraps
    # model.predict(kind="response_params") without modifying the fit.
    params = graph_response_params(idata_treat, model_treat, ["mu", "kappa"])
    mu_da, kappa_da = params["mu"], params["kappa"]
    assert np.isfinite(mu_da.values).all()
    assert np.isfinite(kappa_da.values).all()
    assert (kappa_da.values > 0).all()

    # Cross-check the graph parameters against the log-likelihood bambi stored
    # during fitting: they must agree to floating-point precision.
    _obs_ll = idata_treat.log_likelihood["HeadingRadians"]
    _expected = vonmises_logpdf(
        df["HeadingRadians"].to_numpy(),
        mu_da.transpose(*_obs_ll.dims).values,
        kappa_da.transpose(*_obs_ll.dims).values,
    )
    np.testing.assert_allclose(_expected, _obs_ll.values, rtol=1e-10, atol=1e-10)
    if verbose:
        print("response params from PyMC graph OK; log-likelihood cross-check passed")

    obs_dim = [d for d in mu_da.dims if d not in ("chain", "draw")][0]
    mu_samps = mu_da.stack(sample=("chain", "draw")).transpose("sample", obs_dim).values
    kappa_samps = kappa_da.stack(sample=("chain", "draw")).transpose("sample", obs_dim).values

    indiv_codes = pd.Categorical(df["Individual"], categories=indivs).codes
    light_codes = df["Light"].to_numpy(int)
    group = indiv_codes + nT * light_codes
    G = 2 * nT
    cnt = np.bincount(group, minlength=G).astype(float); cnt[cnt == 0] = np.nan

    z_mu = np.exp(1j * mu_samps)
    sum_re = np.vstack([np.bincount(group, weights=np.real(z_mu[s]), minlength=G) for s in range(len(mu_samps))])
    sum_im = np.vstack([np.bincount(group, weights=np.imag(z_mu[s]), minlength=G) for s in range(len(mu_samps))])
    mu_group_draw = circ_mod(np.arctan2(sum_im / cnt, sum_re / cnt))

    R_obsparam = A_of_kappa(kappa_samps)
    sum_R = np.vstack([np.bincount(group, weights=R_obsparam[s], minlength=G) for s in range(len(kappa_samps))])
    R_group_draw = sum_R / cnt

    mu_off_draw, mu_on_draw = mu_group_draw[:, 0:nT], mu_group_draw[:, nT:2*nT]
    R_off_draw, R_on_draw   = R_group_draw[:, 0:nT], R_group_draw[:, nT:2*nT]
    # Group mean direction of the fitted beetles, comparable with the
    # bootstrap's group mean (the light-off population has no mean direction).
    mu_pop_off_draw = circ_mod(np.angle(np.mean(np.exp(1j * mu_off_draw), axis=1)))
    mu_pop_on_draw = circ_mod(np.angle(np.mean(np.exp(1j * mu_on_draw), axis=1)))
    R_group_off_draw = resultant_length_angles(mu_off_draw, axis=1)
    R_group_on_draw  = resultant_length_angles(mu_on_draw,  axis=1)

    return {
        "indivs": list(indivs),
        "bootG": bootG,
        "boot_mu_off": boot_mu_off, "boot_mu_on": boot_mu_on,
        "boot_R_off": boot_R_off,   "boot_R_on": boot_R_on,
        "mu_pop_off_draw": mu_pop_off_draw, "mu_pop_on_draw": mu_pop_on_draw,
        "mu_off_draw": mu_off_draw, "mu_on_draw": mu_on_draw,
        "R_off_draw": R_off_draw,   "R_on_draw": R_on_draw,
        "R_group_off_draw": R_group_off_draw, "R_group_on_draw": R_group_on_draw,
    }


# ---------------------------------------------------------------------------
# LOIO comparison of the light model with a baseline model.
# ---------------------------------------------------------------------------
def _flat(idata, name):
    return idata.posterior[name].values.reshape(-1)


def _default_backend():
    """JAX (GPU when available) if it is installed, otherwise NumPy."""
    try:
        import jax  # noqa: F401
    except ImportError:
        return "numpy"
    return "jax"


def loio_baseline(idata, df):
    """PSIS LOIO of the baseline model (no light terms).

    The held-out beetle's direction offset (von Mises) is integrated in
    closed form and its concentration offset (Normal) by adaptive
    quadrature (:func:`unwrap.inference.loo_group_marginal`).
    """
    S = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    return loo_group_marginal(
        idata, df["Individual"].astype(str).to_numpy(),
        mu=np.broadcast_to(_flat(idata, "Intercept")[:, None], (S, len(df))),
        eta=np.broadcast_to(_flat(idata, "kappa_Intercept")[:, None], (S, len(df))),
        y=df["HeadingRadians"].to_numpy(float),
        direction_kappa="1|Individual_kappa",
        concentration_sigma="kappa_1|Individual_sigma")


def light_group_log_likelihood(idata, df, *, n_grid=32, n_nodes=8, backend=None):
    """Each beetle's log-likelihood under the light model, with all four of its
    offsets integrated out. Returns ``(ll, labels)``, ``ll`` (draws, beetles).

    The beetle's light-on direction offset ``b1 ~ VonMises(0, k1)`` acts on
    the light-on exits only, which
    :func:`unwrap.inference.group_marginal_log_likelihood` does not cover.
    It is integrated by the trapezoid rule on ``n_grid`` equally spaced
    angles (exponentially accurate for a smooth periodic integrand). At each
    angle the library integrates the rest: the direction intercept offset in
    closed form, and the concentration intercept and light offsets by
    adaptive Gauss-Hermite quadrature with ``n_nodes`` per dimension.
    """
    from scipy.special import logsumexp
    from unwrap.inference import _log_i0

    backend = backend or _default_backend()
    y = df["HeadingRadians"].to_numpy(float)
    x = df["Light"].to_numpy(float)
    ids = df["Individual"].astype(str).to_numpy()
    mu = _flat(idata, "Intercept")[:, None] + _flat(idata, "Light")[:, None] * x[None, :]
    eta = (_flat(idata, "kappa_Intercept")[:, None]
           + _flat(idata, "kappa_Light")[:, None] * x[None, :])
    k1 = _flat(idata, "Light|Individual_kappa")
    log_norm_k1 = np.log(2 * np.pi) + _log_i0(k1)
    parts = []
    for b1 in np.linspace(-np.pi, np.pi, int(n_grid), endpoint=False):
        ll, labels = group_marginal_log_likelihood(
            y, ids, mu + b1 * x[None, :], eta,
            direction_kappa=_flat(idata, "1|Individual_kappa"),
            concentration_sigma=_flat(idata, "kappa_1|Individual_sigma"),
            concentration_slopes=[(_flat(idata, "kappa_Light|Individual_sigma"), x)],
            n_nodes=n_nodes, backend=backend)
        parts.append(ll + (k1 * np.cos(b1) - log_norm_k1)[:, None])
    return logsumexp(np.stack(parts), axis=0) + np.log(2 * np.pi / int(n_grid)), labels


def _gauss_hermite(n_nodes, dim):
    """Standard-normal Gauss-Hermite nodes (dim, Q) and log weights (Q,)."""
    z, w = np.polynomial.hermite_e.hermegauss(int(n_nodes))
    w = w / w.sum()
    grids = np.meshgrid(*([z] * dim), indexing="ij")
    weights = np.meshgrid(*([w] * dim), indexing="ij")
    nodes = np.stack([g.reshape(-1) for g in grids])
    logw = np.sum([np.log(v.reshape(-1)) for v in weights], axis=0)
    return nodes, logw


def _array_module(backend, kappa_link="softplus"):
    """``(xp, log_i0, inverse link, logsumexp)`` for ``"jax"`` (GPU when there is
    one, float64) or ``"numpy"``. ``kappa_link`` is ``"softplus"`` or ``"log"``."""
    if backend == "jax":
        import jax
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        from jax.scipy.special import i0e, logsumexp as jlse
        inverse = {"softplus": jax.nn.softplus, "log": jnp.exp}[kappa_link]
        return jnp, (lambda x: jnp.log(i0e(x)) + x), inverse, jlse
    return np, log_i0, {"softplus": softplus, "log": np.exp}[kappa_link], logsumexp


def group_log_likelihood(y, groups, mu, eta, direction_blocks, concentration_effects,
                         *, n_nodes=48, chunk=2000, max_elements=50_000_000,
                         backend=None, kappa_link="softplus"):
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
    draws are processed ``chunk`` at a time, fewer when a call would hold
    more than ``max_elements`` draw-node-observation values. ``kappa_link``
    is the link of ``eta``, ``"softplus"`` or ``"log"``.
    """
    xp, li0, inverse, lse = _array_module(backend or _default_backend(), kappa_link)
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
        k = inverse(e)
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
        # At most max_elements (draws x nodes x observations) per call, so a
        # fine rule fits in GPU memory.
        step = max(1, min(chunk, max_elements // max(1, logw.size * rows.size)))
        for s0 in range(0, S, step):
            s = slice(s0, min(S, s0 + step))
            out[s, g] = one(rows, s)
    return out, labels


def condition_group_log_likelihood(idata, df, *, n_nodes=48, backend=None, chunk=2000,
                                   kappa_link="softplus"):
    """Each beetle's log-likelihood under the treatment model with its
    directions and concentration offsets integrated out
    (:func:`group_log_likelihood`). A held-out beetle's light-off direction
    returns to its circular-uniform prior (a direction block of
    concentration zero) and its light-on offset to the von Mises population
    around ``on``, both in closed form; the two concentration offsets use
    Gauss-Hermite quadrature with ``n_nodes`` per dimension. On the baseline
    model 48 nodes agree with the library's adaptive rule to 0.014 ELPD and
    96 to 0.0003 (jgraving/unwrap#523). Returns ``(ll, labels)``, ``ll``
    (draws, beetles). With :func:`models.pooled_offsets_model` the light-off
    offset is instead von Mises around ``Intercept``."""
    y = df["HeadingRadians"].to_numpy(float)
    x = df["Light"].to_numpy(float)
    if ON_DIRECTION in idata.posterior:  # the treatment model
        on = _flat(idata, ON_DIRECTION)
        mu, k_off = on[:, None] * x[None, :], np.zeros_like(on)
    else:  # models.pooled_offsets_model
        mu = _flat(idata, "Intercept")[:, None] + _flat(idata, "Light")[:, None] * x[None, :]
        k_off = _flat(idata, KAPPA_OFF)
    eta = (_flat(idata, "kappa_Intercept")[:, None]
           + _flat(idata, "kappa_Light")[:, None] * x[None, :])
    return group_log_likelihood(
        y, df["Individual"].astype(str).to_numpy(), mu, eta,
        direction_blocks=[(k_off, x == 0), (_flat(idata, KAPPA_ON), x == 1)],
        concentration_effects=[(_flat(idata, "kappa_1|Individual_sigma"), np.ones_like(x)),
                               (_flat(idata, "kappa_Light|Individual_sigma"), x)],
        n_nodes=n_nodes, backend=backend, chunk=chunk, kappa_link=kappa_link)


def _group_loo(idata, ll, labels, threshold=0.7):
    """PSIS over a (draws, groups) log-likelihood, as in loo_group_marginal."""
    import arviz as az

    nc, nd = int(idata.posterior.sizes["chain"]), int(idata.posterior.sizes["draw"])
    ll_c = ll.reshape(nc, nd, labels.size)
    tmp = az.from_dict({"posterior": {"_": np.zeros((nc, nd))},
                        "log_likelihood": {"group": ll_c}},
                       dims={"group": ["group"]}, coords={"group": labels})
    elpd_i, k, loo = loo_pointwise(tmp, var_name="group")
    import xarray as xr
    ll_da = xr.DataArray(ll_c, dims=("chain", "draw", "group"), coords={"group": labels})
    return GroupLOO(elpd_i, k, labels, ll_da, loo, threshold)


def loio_light(idata, df, *, n_grid=32, n_nodes=8, backend=None, kappa_link="softplus"):
    """PSIS LOIO of a light model: the treatment model
    (:func:`condition_group_log_likelihood`) or the additive model
    (:func:`light_group_log_likelihood`, with ``n_grid`` and ``n_nodes``).
    ``kappa_link="log"`` scores a treatment model fitted with a log link."""
    if free_light_off(idata.posterior) or pooled_light_off(idata.posterior):
        ll, labels = condition_group_log_likelihood(idata, df, backend=backend,
                                                    kappa_link=kappa_link)
    elif kappa_link != "softplus":
        raise ValueError("the additive model is scored with the softplus link only")
    else:
        ll, labels = light_group_log_likelihood(idata, df, n_grid=n_grid, n_nodes=n_nodes,
                                                backend=backend)
    return _group_loo(idata, ll, labels)


def loio_comparison(idata_baseline, idata_treat, df, *, idata_pooled=None,
                    idata_additive=None, **kw):
    """LOIO ELPD of the models, ranked with paired differences across
    beetles. With ``idata_pooled`` and ``idata_additive``, the pooled
    light-off and additive-offsets models are scored too. Returns
    ``(table, results)``: the treatment model first in ``results``, then the
    pooled and additive models, the baseline last."""
    results = {"Pooled light-on only": loio_light(idata_treat, df, **kw)}
    if idata_pooled is not None:
        results["Pooled per treatment"] = loio_light(idata_pooled, df, **kw)
    if idata_additive is not None:
        results["Pooled contrast"] = loio_light(idata_additive, df, **kw)
    results["No treatment"] = loio_baseline(idata_baseline, df)
    return compare_group_loo(results), results


def loio_by_beetle(results):
    """Per-beetle ELPD of each model, their difference and Pareto k."""
    names = list(results)
    first = results[names[0]]
    out = pd.DataFrame({"beetle": first.groups})
    for nm in names:
        out[f"elpd {nm}"] = results[nm].elpd_i
        out[f"k {nm}"] = results[nm].pareto_k
    out["elpd difference"] = results[names[0]].elpd_i - results[names[1]].elpd_i
    order = np.argsort(pd.to_numeric(out["beetle"], errors="coerce").fillna(np.inf).to_numpy(),
                       kind="stable")
    return out.iloc[order].reset_index(drop=True)


def with_log_likelihood(idata, model):
    """``idata`` with the per-observation log-likelihood of ``model`` stored.

    Evaluated on the PyMC graph (``pm.compute_log_likelihood``, PyMC 6's
    replacement for ``idata_kwargs={"log_likelihood": True}``), after
    :func:`graph_free_rvs` supplies the non-centred ``*_offset`` free
    variables that Bambi does not store. The post-hoc cross-check validates
    the predictive checks against it.
    """
    return pm.compute_log_likelihood(
        graph_free_rvs(idata, model), model=model.backend.model, progressbar=False)


def offset_diagnostics(idata):
    """Sampling diagnostics of the per-beetle offsets, worst case per term.

    The four per-beetle terms (direction with the light off and on, or
    baseline and light response, and concentration baseline and light
    response), summarised with :func:`unwrap.circular.circular_summary`
    (circular for the directions): the number of offsets, the highest R-hat
    and the lowest bulk and tail ESS of each term.
    """
    direction = ([OFF_DIRECTIONS, ON_OFFSETS] if free_light_off(idata.posterior)
                 else ["off|Individual", ON_OFFSETS] if pooled_light_off(idata.posterior)
                 else ["1|Individual", "Light|Individual"])
    summary = circular_summary(
        idata,
        var_names=[*direction, "kappa_1|Individual", "kappa_Light|Individual"],
        circ_var_names=direction)
    return (summary
            .groupby(summary.index.str.replace(r"\[.*\]$", "", regex=True), sort=False)
            .agg(n=("r_hat", "size"), max_r_hat=("r_hat", "max"),
                 min_ess_bulk=("ess_bulk", "min"), min_ess_tail=("ess_tail", "min")))
