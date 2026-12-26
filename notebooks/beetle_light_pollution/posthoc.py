"""Post-hoc computations for the beetle light-pollution notebook.

The model-structure helpers (each beetle's direction per condition, the
between-beetle agreement), the supplemental posterior-predictive check
(bootstrap data vs posterior model statistics, with a cross-check of the
graph response parameters against the log-likelihood bambi stored during
fitting) and leave-one-beetle-out (LOIO) ELPD. The notebook calls these
functions as one-liners; figure construction is in ``plots.py``.
"""

import copy
import warnings

import numpy as np
import pandas as pd
import pymc as pm

from unwrap.bootstrap import bootstrap_mean_vector, hierarchical_bootstrap, sorted_groups
from unwrap.circular import wrap_pi, resultant_length
from unwrap.diagnostics import check_convergence
from unwrap.intervals import circ_hdi_centered, linear_hdi_mean
from unwrap.vonmises import resultant_length_from_concentration
from unwrap.loo import (
    compare_elpd, group_marginal_log_likelihood, loo_group_marginal, psis_group_loo,
)
from unwrap.posterior import crosscheck_vonmises_loglike, graph_free_rvs, graph_response_params
from scipy.special import logsumexp

from unwrap.vonmises import log_i0
from unwrap.link.numpy import circular_modulo, softplus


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


def individual_values(post, name):
    """``post[name]`` as (chain, draw, beetle)."""
    da = post[name]
    dim = [d for d in da.dims if d not in ("chain", "draw")][0]
    return da.transpose("chain", "draw", dim).values


def population_draws(post, name):
    """The draws of a population-level (scalar) parameter as (chain, draw)."""
    return post[name].transpose("chain", "draw").values


def population_directions(post):
    """The population mean direction with the light off and on, (chain, draw)
    each. With the treatment model the light-off population is circular
    uniform, with no mean direction, and the first entry is ``None``."""
    if free_light_off(post):
        return None, circular_modulo(population_draws(post, ON_DIRECTION))
    a = population_draws(post, "Intercept")
    return circular_modulo(a), circular_modulo(a + population_draws(post, "Light"))  # pooled, additive


def individual_directions(post):
    """Each fitted beetle's mean direction with the light off and on, two
    (chain, draw, beetle) arrays."""
    if free_light_off(post):
        off = individual_values(post, OFF_DIRECTIONS)
        on = population_draws(post, ON_DIRECTION)[..., None] + individual_values(post, ON_OFFSETS)
        return circular_modulo(off), circular_modulo(on)
    a, b = population_draws(post, "Intercept")[..., None], population_draws(post, "Light")[..., None]
    if pooled_light_off(post):
        return (circular_modulo(a + individual_values(post, "off|Individual")),
                circular_modulo(a + b + individual_values(post, ON_OFFSETS)))
    base = individual_values(post, "1|Individual")
    return (circular_modulo(a + base),
            circular_modulo(a + b + base + individual_values(post, "Light|Individual")))


def between_agreement(post):
    """Agreement among the fitted beetles in each condition, per draw, shape
    (2, S): the resultant length of their mean directions. It summarises
    these ten beetles only (an observed-sample estimand)."""
    off, on = individual_directions(post)
    n = off.shape[-1]
    return np.stack([resultant_length(off.reshape(-1, n), axis=1),
                     resultant_length(on.reshape(-1, n), axis=1)])


def fitted_individual_density(post, theta, *, n_draws=1000):
    """The heading density averaged over the fitted beetles, each with its
    own direction and concentration, at bearings ``theta``, for ``n_draws``
    evenly spaced posterior draws: shape (2, n_draws, len(theta)), light off
    and on. A summary of these beetles (as :func:`between_agreement`)."""
    from scipy.stats import vonmises

    S = post.sizes["chain"] * post.sizes["draw"]
    idx = np.linspace(0, S - 1, min(n_draws, S)).round().astype(int)
    mu = [d.reshape(S, -1)[idx] for d in individual_directions(post)]
    a0 = population_draws(post, "kappa_Intercept").reshape(-1)[idx, None]
    a1 = population_draws(post, "kappa_Light").reshape(-1)[idx, None]
    o0 = individual_values(post, "kappa_1|Individual").reshape(S, -1)[idx]
    o1 = individual_values(post, "kappa_Light|Individual").reshape(S, -1)[idx]
    kappa = [softplus(a0 + o0), softplus(a0 + a1 + o0 + o1)]
    out = np.empty((2, idx.size, theta.size))
    for c in range(2):
        for s in range(idx.size):
            out[c, s] = vonmises.pdf(theta[:, None], kappa[c][s][None, :],
                                loc=mu[c][s][None, :]).mean(axis=1)
    return out


def new_individual_density(post, theta, *, n_draws=1000, n_individuals=200, seed=20261220):
    """The predictive heading density of a new beetle at bearings ``theta``,
    for any of the four models.

    Per posterior draw, the average over ``n_individuals`` simulated beetles of
    their von Mises densities, with concentration offsets drawn from their
    fitted Normal distributions and direction offsets from their fitted von
    Mises distributions. With no light-off population direction (the
    treatment model) a new beetle's light-off direction is circular uniform,
    so its density is exactly ``1 / (2 pi)``. The baseline model has one
    density for both conditions. Shape (2, n_draws, len(theta)), light off
    and on."""
    from scipy.stats import vonmises

    rng = np.random.default_rng(seed)
    S = post.sizes["chain"] * post.sizes["draw"]
    idx = np.linspace(0, S - 1, min(n_draws, S)).round().astype(int)
    has_light = "kappa_Light" in post

    def fixed(name):
        return population_draws(post, name).reshape(-1)[idx][:, None]

    def offsets(name):
        return vonmises.rvs(fixed(name), size=(idx.size, n_individuals), random_state=rng)

    z0 = rng.standard_normal((idx.size, n_individuals)) * fixed("kappa_1|Individual_sigma")
    kappa = [softplus(fixed("kappa_Intercept") + z0)]
    if has_light:
        z1 = rng.standard_normal((idx.size, n_individuals)) * fixed("kappa_Light|Individual_sigma")
        kappa.append(softplus(fixed("kappa_Intercept") + fixed("kappa_Light") + z0 + z1))
        population = [None if centre is None else centre.reshape(-1)[idx][:, None]
                      for centre in population_directions(post)]
    if not has_light:
        mu = [fixed("Intercept") + offsets("1|Individual_kappa")]
    elif free_light_off(post):
        mu = [None, population[1] + offsets(KAPPA_ON)]
    elif pooled_light_off(post):
        mu = [population[0] + offsets(KAPPA_OFF), population[1] + offsets(KAPPA_ON)]
    else:  # additive: the light-on offset is added to the light-off offset
        base = offsets("1|Individual_kappa")
        mu = [population[0] + base, population[1] + base + offsets("Light|Individual_kappa")]

    out = np.empty((2, idx.size, theta.size))
    for c, (centre, k) in enumerate(zip(mu, kappa)):
        if centre is None:
            out[c] = 1 / (2 * np.pi)
            continue
        for s in range(idx.size):
            out[c, s] = vonmises.pdf(theta[:, None], k[s][None, :],
                                loc=centre[s][None, :]).mean(axis=1)
    if not has_light:
        out[1] = out[0]
    return out


#: The rows of :func:`population_table`: what a parameter describes, its name
#: in the four models, and how its draws are put on a readable scale.
POPULATION_ROWS = (
    ("Mean direction between beetles, both conditions", ("Intercept",), "direction"),
    ("Mean direction between beetles, light off", ("Intercept",), "direction"),
    ("Mean direction between beetles, light on", ("Intercept", "Light"), "direction"),
    ("Mean direction between beetles, light on", ("on",), "direction"),
    ("Concentration between beetles, κ_μ: both conditions", ("1|Individual_kappa",), "value"),
    ("Concentration between beetles, κ_μ: light off", ("1|Individual_kappa",), "value"),
    ("Concentration of the beetles' turns, κ_turn", ("Light|Individual_kappa",), "value"),
    ("Concentration between beetles, κ_μ: light off", (KAPPA_OFF,), "value"),
    ("Concentration between beetles, κ_μ: light on", (KAPPA_ON,), "value"),
    ("Concentration within a typical beetle, κ: both conditions", ("kappa_Intercept",), "softplus"),
    ("Concentration within a typical beetle, κ: light off", ("kappa_Intercept",), "softplus"),
    ("Concentration within a typical beetle, κ: light on", ("kappa_Intercept", "kappa_Light"),
     "softplus"),
    ("Differences between beetles in κ, before softplus (SD)", ("kappa_1|Individual_sigma",),
     "value"),
    ("Differences between beetles in the change of κ with the light, before softplus (SD)",
     ("kappa_Light|Individual_sigma",), "value"),
)


def population_table(idata, hdi_prob=0.90):
    """The population parameters of a model, one row each: what the parameter
    describes, its posterior mean and 90% HDI on a readable scale (directions
    in degrees clockwise from north, concentrations as κ), and its names in
    the code. Parameters that add up are added draw by draw."""
    post = idata.posterior
    has_light = "kappa_Light" in post
    rows = []
    for label, names, scale in POPULATION_ROWS:
        pooled_conditions = "both conditions" in label
        if not all(name in post for name in names) or (
                pooled_conditions == has_light and not label.startswith("Differences")):
            continue
        draws = sum(population_draws(post, name) for name in names).reshape(-1)
        if scale == "direction":
            mean, low, high = np.rad2deg(circ_hdi_centered(draws, hdi_prob))
            mean = mean % 360  # and the ends within half a turn of it
            values = [f"{mean + (v - mean + 180) % 360 - 180:.0f}°" for v in (mean, low, high)]
        else:
            draws = softplus(draws) if scale == "softplus" else draws
            values = [f"{v:.1f}" for v in linear_hdi_mean(draws, hdi_prob=hdi_prob)]
        rows.append((label, values[0], f"{values[1]} to {values[2]}", " + ".join(names)))
    return pd.DataFrame(rows, columns=["Parameter", "Mean", f"{hdi_prob:.0%} HDI",
                                       "Name in the code"]).set_index("Parameter")


def sampling_checks(idata):
    """The convergence checks of a fit in one row: divergences, the highest
    R-hat and the lowest bulk and tail ESS over every parameter (circular
    for the directions)."""
    post = idata.posterior
    directions = [name for name in ("Intercept", "Light", "on", OFF_DIRECTIONS, "1|Individual",
                                    "Light|Individual", "off|Individual", ON_OFFSETS)
                  if name in post]
    checks = check_convergence(idata, directions).by_variable()
    return pd.Series({"divergences": int(idata.sample_stats.diverging.sum()),
                      "highest R-hat": f"{checks['max_r_hat'].max():.3f}",
                      "lowest bulk ESS": int(checks["min_ess_bulk"].min()),
                      "lowest tail ESS": int(checks["min_ess_tail"].min())}, dtype=object)


def population_agreement(post):
    """Agreement among a population of beetles, per draw: the mean resultant
    length ``A(kappa)`` of each condition's population of directions, the
    agreement a new beetle shares with it. A list (off, on) of (S,) arrays,
    zero with the light off under the treatment model (no shared light-off
    direction, so a new beetle agrees with none), ``None`` with the light on
    under the additive model (its light-on directions are a
    sum of two offsets)."""
    if free_light_off(post):
        a_on = resultant_length_from_concentration(population_draws(post, KAPPA_ON).reshape(-1))
        return [np.zeros_like(a_on), a_on]
    if pooled_light_off(post):
        return [resultant_length_from_concentration(population_draws(post, name).reshape(-1))
                for name in (KAPPA_OFF, KAPPA_ON)]
    kappa = population_draws(post, "1|Individual_kappa").reshape(-1)
    return [resultant_length_from_concentration(kappa), None]


# ---------------------------------------------------------------------------
# PyMC-graph evaluation helpers for the non-centered fit.
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Section 3: supplemental PPC statistics (bootstrap data vs posterior model).
# ---------------------------------------------------------------------------
def ppc_bootstrap_stats(idata_treat, model_treat, df, *, verbose=True):
    """Bootstrap (data) vs posterior (model) PPC statistics for the
    treatment fit: the nonparametric hierarchical group bootstrap, the
    within-condition per-individual bootstraps, and the per-draw per-group
    directions and concentrations from the posterior (graph response
    parameters, cross-checked against the stored log-likelihood).

    Returns a dict of the draws that :func:`ppc_summary` summarizes.
    """
    # ----------------------------
    # Data Processing
    # ----------------------------
    # df = df_blocks.copy()  # Commented out per request
    df = df.copy()
    df["Individual"] = df["Individual"].astype(str).str.replace(r"^observation088-", "", regex=True)
    indivs = sorted_groups(df["Individual"])
    nT = len(indivs)

    # ----------------------------
    # Bootstrap routines
    # ----------------------------
    groups = hierarchical_bootstrap(df["HeadingRadians"], df["Individual"], df["Light"],
                                    n_boot=2000, seed=123)
    bootG = {f"{stat}_{name}": groups[light][i] for light, name in enumerate(("off", "on"))
             for i, stat in enumerate(("mu", "R"))}
    boot_mu_off, boot_mu_on, boot_R_off, boot_R_on = {}, {}, {}, {}

    for j, t in enumerate(indivs):
        y_off = df.loc[(df["Individual"] == t) & (df["Light"] == 0), "HeadingRadians"].dropna().to_numpy(float)
        y_on  = df.loc[(df["Individual"] == t) & (df["Light"] == 1), "HeadingRadians"].dropna().to_numpy(float)

        m_b, r_b = bootstrap_mean_vector(y_off, n_boot=1500, seed=1000 + j)
        boot_mu_off[t], boot_R_off[t] = m_b, r_b
        m_b, r_b = bootstrap_mean_vector(y_on, n_boot=1500, seed=2000 + j)
        boot_mu_on[t], boot_R_on[t] = m_b, r_b

    # ----------------------------
    # Posterior Stats (idata_treat and model_treat)
    # ----------------------------

    # Bambi >= 0.22 applies each component's actual link here
    # (bambinos/bambi#1085); graph_response_params wraps
    # model.predict(kind="response_params") without modifying the fit.
    params = graph_response_params(idata_treat, model_treat, ["mu", "kappa"])
    mu_da, kappa_da = params["mu"], params["kappa"]
    assert (kappa_da.values > 0).all()
    crosscheck_vonmises_loglike(idata_treat, mu_da, kappa_da, df["HeadingRadians"],
                                response="HeadingRadians")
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
    mu_group_draw = wrap_pi(np.arctan2(sum_im / cnt, sum_re / cnt))

    R_obsparam = resultant_length_from_concentration(kappa_samps)
    sum_R = np.vstack([np.bincount(group, weights=R_obsparam[s], minlength=G) for s in range(len(kappa_samps))])
    R_group_draw = sum_R / cnt

    mu_off_draw, mu_on_draw = mu_group_draw[:, 0:nT], mu_group_draw[:, nT:2*nT]
    R_off_draw, R_on_draw   = R_group_draw[:, 0:nT], R_group_draw[:, nT:2*nT]
    # Group mean direction of the fitted beetles, comparable with the
    # bootstrap's group mean (the light-off population has no mean direction).
    mu_pop_off_draw = wrap_pi(np.angle(np.mean(np.exp(1j * mu_off_draw), axis=1)))
    mu_pop_on_draw = wrap_pi(np.angle(np.mean(np.exp(1j * mu_on_draw), axis=1)))
    R_group_off_draw = resultant_length(mu_off_draw, axis=1)
    R_group_on_draw  = resultant_length(mu_on_draw,  axis=1)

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


def ppc_summary(ppc, hdi_prob=0.90):
    """The draws of :func:`ppc_bootstrap_stats` as a table of means and HDIs.

    One row per ``source`` (``"bootstrap"`` of the data or ``"posterior"``),
    ``condition`` (``"off"`` or ``"on"``) and ``beetle``, whose name is empty
    for the group. ``mu_mean``, ``mu_low`` and ``mu_high`` are the mean
    direction in radians, and ``R_mean``, ``R_low`` and ``R_high`` the mean
    resultant length: of the beetles' mean directions for the group, and of
    the headings for a beetle. A beetle with no headings in a condition has no
    bootstrap row there.
    """
    rows = []

    def add(individual, condition, source, mu, R):
        mu, R = mu[~np.isnan(mu)], R[~np.isnan(R)]
        if mu.size:
            rows.append((individual, condition, source, *circ_hdi_centered(mu, hdi_prob),
                         *linear_hdi_mean(R, hdi_prob=hdi_prob)))

    for condition in ("off", "on"):
        add("", condition, "bootstrap", ppc["bootG"][f"mu_{condition}"], ppc["bootG"][f"R_{condition}"])
        add("", condition, "posterior", ppc[f"mu_pop_{condition}_draw"], ppc[f"R_group_{condition}_draw"])
        for j, individual in enumerate(ppc["indivs"]):
            add(individual, condition, "bootstrap",
                ppc[f"boot_mu_{condition}"][individual], ppc[f"boot_R_{condition}"][individual])
            add(individual, condition, "posterior",
                ppc[f"mu_{condition}_draw"][:, j], ppc[f"R_{condition}_draw"][:, j])
    return pd.DataFrame(rows, columns=["beetle", "condition", "source", "mu_mean", "mu_low", "mu_high",
                                       "R_mean", "R_low", "R_high"])


# ---------------------------------------------------------------------------
# LOIO comparison of the light model with a baseline model.
# ---------------------------------------------------------------------------
def flat_draws(idata, name):
    """The draws of a scalar parameter with the chains joined into one array."""
    return idata.posterior[name].values.reshape(-1)


def default_backend():
    """JAX (GPU when available) if it is installed, otherwise NumPy."""
    try:
        import jax  # noqa: F401
    except ImportError:
        return "numpy"
    return "jax"


def group_loo_baseline(idata, df):
    """PSIS LOIO of the baseline model (no light terms).

    The held-out beetle's direction offset (von Mises) is integrated in
    closed form and its concentration offset (Normal) by adaptive
    quadrature (:func:`unwrap.loo.loo_group_marginal`).
    """
    S = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    return loo_group_marginal(
        idata, df["Individual"].astype(str).to_numpy(),
        mu=np.broadcast_to(flat_draws(idata, "Intercept")[:, None], (S, len(df))),
        eta=np.broadcast_to(flat_draws(idata, "kappa_Intercept")[:, None], (S, len(df))),
        y=df["HeadingRadians"].to_numpy(float),
        direction_kappa="1|Individual_kappa",
        concentration_sigma="kappa_1|Individual_sigma")


def light_group_log_likelihood(idata, df, *, n_grid=32, n_nodes=8, backend=None):
    """Each beetle's log-likelihood under the light model, with all four of its
    offsets integrated out. Returns ``(ll, labels)``, ``ll`` (draws, beetles).

    The beetle's light-on direction offset ``b1 ~ VonMises(0, k1)`` acts on
    the light-on exits only, which
    :func:`unwrap.loo.group_marginal_log_likelihood` does not cover.
    It is integrated by the trapezoid rule on ``n_grid`` equally spaced
    angles (exponentially accurate for a smooth periodic integrand). At each
    angle the library integrates the rest: the direction intercept offset in
    closed form, and the concentration intercept and light offsets by
    adaptive Gauss-Hermite quadrature with ``n_nodes`` per dimension.
    """
    from scipy.special import logsumexp
    from unwrap.vonmises import log_i0

    backend = backend or default_backend()
    y = df["HeadingRadians"].to_numpy(float)
    x = df["Light"].to_numpy(float)
    ids = df["Individual"].astype(str).to_numpy()
    mu = flat_draws(idata, "Intercept")[:, None] + flat_draws(idata, "Light")[:, None] * x[None, :]
    eta = (flat_draws(idata, "kappa_Intercept")[:, None]
           + flat_draws(idata, "kappa_Light")[:, None] * x[None, :])
    k1 = flat_draws(idata, "Light|Individual_kappa")
    log_norm_k1 = np.log(2 * np.pi) + log_i0(k1)
    parts = []
    for b1 in np.linspace(-np.pi, np.pi, int(n_grid), endpoint=False):
        ll, labels = group_marginal_log_likelihood(
            y, ids, mu + b1 * x[None, :], eta,
            direction_kappa=flat_draws(idata, "1|Individual_kappa"),
            concentration_sigma=flat_draws(idata, "kappa_1|Individual_sigma"),
            concentration_slopes=[(flat_draws(idata, "kappa_Light|Individual_sigma"), x)],
            n_nodes=n_nodes, backend=backend)
        parts.append(ll + (k1 * np.cos(b1) - log_norm_k1)[:, None])
    return logsumexp(np.stack(parts), axis=0) + np.log(2 * np.pi / int(n_grid)), labels


def gauss_hermite(n_nodes, dim):
    """Standard-normal Gauss-Hermite nodes (dim, Q) and log weights (Q,)."""
    z, w = np.polynomial.hermite_e.hermegauss(int(n_nodes))
    w = w / w.sum()
    grids = np.meshgrid(*([z] * dim), indexing="ij")
    weights = np.meshgrid(*([w] * dim), indexing="ij")
    nodes = np.stack([g.reshape(-1) for g in grids])
    logw = np.sum([np.log(v.reshape(-1)) for v in weights], axis=0)
    return nodes, logw


def array_module(backend, kappa_link="softplus"):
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
    xp, li0, inverse, lse = array_module(backend or default_backend(), kappa_link)
    y = np.asarray(y, float)
    groups = np.asarray(groups)
    labels = np.unique(groups)
    masks = [np.asarray(m, bool) for _, m in direction_blocks]
    if np.any(np.sum(masks, axis=0) > 1):
        raise ValueError("direction blocks overlap")
    nodes, logw = gauss_hermite(n_nodes, len(concentration_effects))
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
        on = flat_draws(idata, ON_DIRECTION)
        mu, k_off = on[:, None] * x[None, :], np.zeros_like(on)
    else:  # models.pooled_offsets_model
        mu = flat_draws(idata, "Intercept")[:, None] + flat_draws(idata, "Light")[:, None] * x[None, :]
        k_off = flat_draws(idata, KAPPA_OFF)
    eta = (flat_draws(idata, "kappa_Intercept")[:, None]
           + flat_draws(idata, "kappa_Light")[:, None] * x[None, :])
    return group_log_likelihood(
        y, df["Individual"].astype(str).to_numpy(), mu, eta,
        direction_blocks=[(k_off, x == 0), (flat_draws(idata, KAPPA_ON), x == 1)],
        concentration_effects=[(flat_draws(idata, "kappa_1|Individual_sigma"), np.ones_like(x)),
                               (flat_draws(idata, "kappa_Light|Individual_sigma"), x)],
        n_nodes=n_nodes, backend=backend, chunk=chunk, kappa_link=kappa_link)


def group_loo_light(idata, df, *, n_grid=32, n_nodes=8, backend=None, kappa_link="softplus"):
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
    sizes = idata.posterior.sizes
    return psis_group_loo(ll.reshape(sizes["chain"], sizes["draw"], labels.size), labels)


def group_loo_comparison(idata_baseline, idata_treat, df, *, idata_pooled=None,
                    idata_additive=None, refits=None, **kw):
    """LOIO ELPD of the models, ranked with paired differences across
    beetles. With ``idata_pooled`` and ``idata_additive``, the pooled
    light-off and additive-offsets models are scored too. ``refits`` is
    ``{(model name, beetle): fit without that beetle}``: these beetles are
    scored exactly, from the refit (:func:`exact_scores`). Returns
    ``(table, results)``: the treatment model first in ``results``, then the
    pooled and additive models, the baseline last."""
    results = {"Pooled light-on only": group_loo_light(idata_treat, df, **kw)}
    if idata_pooled is not None:
        results["Pooled per treatment"] = group_loo_light(idata_pooled, df, **kw)
    if idata_additive is not None:
        results["Pooled contrast"] = group_loo_light(idata_additive, df, **kw)
    results["No treatment"] = group_loo_baseline(idata_baseline, df)
    if refits:
        results = exact_scores(results, refits, df)
    return compare_elpd(results), results


def held_out_elpd(idata, held_out, *, baseline=False):
    """Log predictive density of one held-out beetle's exits under a fit
    without that beetle. ``held_out`` holds the rows of that beetle, and
    ``baseline`` marks the model without light terms."""
    held_out = held_out.assign(Individual=held_out["Individual"].astype(str))
    score = group_loo_baseline if baseline else group_loo_light
    with warnings.catch_warnings():  # PSIS, computed alongside, isn't used here
        warnings.simplefilter("ignore", UserWarning)
        log_lik = score(idata, held_out).log_lik.values
    if log_lik.shape[2] != 1:
        raise ValueError(f"{log_lik.shape[2]} beetles held out, expected one")
    return float(logsumexp(log_lik) - np.log(log_lik.size))


def exact_scores(results, refits, df):
    """``results`` with the PSIS score of each beetle in ``refits``
    (``{(model name, beetle): fit without that beetle}``) replaced by its
    exact score. The Pareto k values stay those of PSIS."""
    results = {name: copy.copy(result) for name, result in results.items()}
    for (name, individual), idata in refits.items():
        result = results[name]
        rows = df[df["Individual"].astype(str) == individual]
        elpd = held_out_elpd(idata, rows, baseline=name == "No treatment")
        result.elpd_i = np.where(result.groups.astype(str) == individual, elpd, result.elpd_i)
    return results


def group_loo_by_individual(results):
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
