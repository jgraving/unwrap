"""Post-hoc computations for the beetle light-pollution notebook.

The change-in-dispersion ($\\kappa_\\mu$) analysis and the supplemental
posterior-predictive check are heavy post-hoc passes over the fitted model's
posterior: per-individual mean-direction estimates with von Mises fits of
their concentration (section "Extract individual $\\mu$ estimates"), the same
fit repeated for every MCMC draw (section "Extract $\\kappa_\\mu$ estimates
for each draw"), and the bootstrap (data) vs posterior (model) PPC statistics
(bootstrap resampling, per-draw per-group directions and concentrations from
the posterior, and a cross-check of the graph response parameters against the
log-likelihood bambi stored during fitting). The notebook calls these
functions as one-liners; figure construction is in ``plots.py``.

The computations are transcribed verbatim from the notebook's former inline
cells, including their upstream quirks (e.g. the intercept's failed-draw
fallback in :func:`kappamu_per_draw` writing into the light slot).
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
from unwrap.link.numpy import circular_modulo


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
KAPPA_OFF = "off|Individual_kappa"
KAPPA_ON = "on|Individual_kappa"


def per_condition(post):
    """True for the treatment model (one direction offset per beetle and
    condition), False for :func:`models.additive_offsets_model`."""
    return "off|Individual" in post


def offset_dim(post):
    """The beetle dimension of the direction offsets."""
    name = "off|Individual" if per_condition(post) else "1|Individual"
    return [d for d in post[name].dims if d not in ("chain", "draw")][0]


def direction_offsets(post):
    """Each beetle's direction offset with the light off and on, as two
    (chain, draw, beetle) arrays. In the additive model the light-on offset is
    the baseline offset plus the light offset."""
    dim = offset_dim(post)

    def get(name):
        return post[name].transpose("chain", "draw", dim).values

    if per_condition(post):
        return get("off|Individual"), get("on|Individual")
    base = get("1|Individual")
    return base, base + get("Light|Individual")


def between_agreement(post):
    """Between-beetle agreement in each condition, per draw, shape (2, S).

    For the treatment model, the agreement expected for a new beetle: the mean
    resultant length of each condition's offset population, ``A(k_off)`` and
    ``A(k_on)``. For the additive model, whose population cannot describe
    agreement rising with the light on, the resultant length of the fitted
    beetles' mean directions (a summary of these beetles only)."""
    if per_condition(post):
        return np.stack([A_of_kappa(post[k].transpose("chain", "draw").values.reshape(-1))
                         for k in (KAPPA_OFF, KAPPA_ON)])
    off, on = direction_offsets(post)
    mu0 = post["Intercept"].transpose("chain", "draw").values[..., None]
    mu1 = mu0 + post["Light"].transpose("chain", "draw").values[..., None]
    n = off.shape[-1]
    return np.stack([
        resultant_length_angles(circular_modulo(mu0 + off).reshape(-1, n), axis=1),
        resultant_length_angles(circular_modulo(mu1 + on).reshape(-1, n), axis=1),
    ])


# ---------------------------------------------------------------------------
# Section 1: individual mu estimates + kappa_mu (was cell "Extract individual
# mu estimates and calculate mean kappa_mu").
# ---------------------------------------------------------------------------
def extract_mu_effects(idata_treat, df):
    """Fixed and random effects of the mean direction, plus the individual
    IDs, from the treatment fit's posterior (verbatim extraction)."""
    # --- 1.1. Extract Fixed Effects (Common-level) for mu ---
    mu_intercept_fixed = idata_treat.posterior["Intercept"].values  # Note: No 'mu_' prefix if it's the default component
    mu_light_fixed = idata_treat.posterior["Light"].values

    # --- 1.2. Extract Random Effects (Group-specific) for mu ---
    # Light-off offset and light response (on minus off), for either model.
    off, on = direction_offsets(idata_treat.posterior)
    mu_intercept_random = off
    mu_light_random = on - off

    # --- 1.3. Get the list of individual IDs ---
    individual_ids = df['Individual'].unique()
    n_individuals = len(individual_ids)

    return {
        "mu_intercept_fixed": mu_intercept_fixed,
        "mu_light_fixed": mu_light_fixed,
        "mu_intercept_random": mu_intercept_random,
        "mu_light_random": mu_light_random,
        "individual_ids": individual_ids,
        "n_individuals": n_individuals,
    }


def kappamu_individual(idata_treat, df, *, verbose=True):
    """Post-hoc estimate of the second-level concentration $\\kappa_\\mu$:
    the concentration of the (per-individual) distribution of individual
    mean-direction estimates, off and on.

    Returns a dict with the per-individual estimates and the four fitted
    (mixture) parameters. Prints the two ``--- Kappa_mu ... ---`` summary
    lines (as the original cell did).
    """
    e = extract_mu_effects(idata_treat, df)
    mu_intercept_fixed = e["mu_intercept_fixed"]
    mu_light_fixed = e["mu_light_fixed"]
    mu_intercept_random = e["mu_intercept_random"]
    mu_light_random = e["mu_light_random"]

    # Sum the fixed and random effects for each draw and individual
    mu_intercept_draws = circular_modulo(mu_intercept_fixed[..., np.newaxis] + mu_intercept_random)

    # Calculate the mean posterior direction (often the circular mean or just the arithmetic mean of the posterior)
    mu_intercept_individual_estimates = circular_modulo(circmean(mu_intercept_draws, axis=(0, 1)))

    # for the light on condition
    mu_light_draws = circular_modulo(
        mu_intercept_fixed[..., np.newaxis] + mu_light_fixed[..., np.newaxis] +
        mu_intercept_random + mu_light_random
    )

    # Calculate the mean posterior direction (point estimate)
    mu_light_individual_estimates = circular_modulo(circmean(mu_light_draws, axis=(0, 1)))

    # Fit the von Mises distribution to the set of individual mu estimates
    # fscale=1 fixes the scale parameter to 1
    kappa_mu_intercept_fit, mu_mu_intercept_fit, scale_fit = vonmises.fit(
        mu_intercept_individual_estimates, fscale=1
    )
    # N.B. an alternative method would be:
    kappa_mu_intercept_fit = inverse_bessel_ratio(resultant_length_angles(mu_intercept_individual_estimates))
    if verbose:
        print(f"\n--- Kappa_mu from the Distribution of Individual Mu (Intercept) ---")
        print(f"The Kappa_mu (concentration) of the individual mu estimates: {kappa_mu_intercept_fit:.4f}")
    # The estimated mu_mu_intercept_fit is the overall mean of the individual means.

    # Fit the von Mises distribution to the set of individual mu estimates
    kappa_mu_light_fit, mu_mu_light_fit, scale_fit = vonmises.fit(
        mu_light_individual_estimates, fscale=1
    )
    # N.B. an alternative method would be:
    # kappa_mu_light_fit = inverse_bessel_ratio(resultant_length_angles(mu_light_individual_estimates))

    if verbose:
        print(f"\n--- Kappa_mu from the Distribution of Individual Mu (Light) ---")
        print(f"The Kappa_mu (concentration) of the individual mu estimates: {kappa_mu_light_fit:.4f}")

    return {
        "mu_intercept_individual_estimates": mu_intercept_individual_estimates,
        "mu_light_individual_estimates": mu_light_individual_estimates,
        "kappa_mu_intercept_fit": float(kappa_mu_intercept_fit),
        "mu_mu_intercept_fit": mu_mu_intercept_fit,
        "kappa_mu_light_fit": float(kappa_mu_light_fit),
        "mu_mu_light_fit": mu_mu_light_fit,
    }


# ---------------------------------------------------------------------------
# Section 2: kappa_mu for each draw (was cell "Extract kappa_mu estimates for
# each draw").
# ---------------------------------------------------------------------------
def kappamu_per_draw(idata_treat, df, *, verbose=True):
    """Per-draw second-level $\\kappa_\\mu$ posterior (a von Mises fit of the
    per-individual mean directions repeated for every MCMC draw).

    Returns ``{"id_data": <flat ArviZ dict>, "kappamu_intercept_posterior",
    "kappamu_light_posterior", "kappamu_delta_posterior"}``. Prints the
    progress and the two summary header lines (as the original cell did);
    the ``az.summary`` display is left to the caller.
    """
    e = extract_mu_effects(idata_treat, df)
    mu_intercept_fixed = e["mu_intercept_fixed"]
    mu_light_fixed = e["mu_light_fixed"]
    mu_intercept_random = e["mu_intercept_random"]
    mu_light_random = e["mu_light_random"]

    # --- 2.2. Determine Iteration Count and Individual Count ---
    n_chain, n_draws, n_individuals = mu_intercept_random.shape
    total_draws = n_chain * n_draws

    # Initialize an array to store the second-level kappa for each draw
    kappamu_intercept_posterior = np.empty(total_draws)
    kappamu_light_posterior = np.empty(total_draws)
    kappamu_delta_posterior = np.empty(total_draws)

    # --- 2.3. Reshape all arrays for easier iteration (Combine chains and draws) ---
    # Shape is now (total_draws, n_individuals)
    mu_i_random_flat = mu_intercept_random.reshape(total_draws, n_individuals)
    mu_L_random_flat = mu_light_random.reshape(total_draws, n_individuals)
    mu_I_fixed_flat = mu_intercept_fixed.reshape(total_draws, 1)
    mu_L_fixed_flat = mu_light_fixed.reshape(total_draws, 1)

    # --- 2.4. Loop through every draw and fit the von Mises distribution ---
    if verbose:
        print(f"Calculating second-level kappamu for {total_draws} draws...")

    for i in range(total_draws):

        # 1. Calculate the individual-level mu for the current draw (Light condition)
        # The sum: fixed_I + fixed_L + random_I + random_L
        mu_intercept_individual_draw = (
            mu_I_fixed_flat[i] +
            mu_i_random_flat[i]
        )
        mu_light_individual_draw = (
            mu_I_fixed_flat[i] + mu_L_fixed_flat[i] +
            mu_i_random_flat[i] + mu_L_random_flat[i]
        )

        # 2. Wrap the angles to the preferred [-pi, pi) range
        mu_intercept_wrapped = circular_modulo(mu_intercept_individual_draw)
        mu_light_wrapped = circular_modulo(mu_light_individual_draw)

        # 3. Fit the von Mises distribution to this set of wrapped individual means
        # fscale=1 fixes the scale
        try:
            kappamu_intercept_fit, _, _ = vonmises.fit(mu_intercept_wrapped, fscale=1)
            # equivalently, but using mean vector length rather than MLE fit
            # kappamu_intercept_fit = inverse_bessel_ratio(directional_stats([mu_intercept_wrapped]).mean_resultant_length) #some potential for bias (rho == 1.0)
            kappamu_intercept_posterior[i] = kappamu_intercept_fit
        except RuntimeError:
            # Handle cases where the MLE optimizer fails (e.g., if all mu's are identical)
            # Assigning a high kappa value, or skipping the draw might be necessary.
            # Here we assign a NaN, which will be filtered later.
            # kappamu_light_posterior[i] = np.nan
            kappamu_light_posterior[i] = 100#high enough
        try:
            kappamu_light_fit, _, _ = vonmises.fit(mu_light_wrapped, fscale=1)
            # kappamu_light_fit = inverse_bessel_ratio(directional_stats([mu_light_wrapped]).mean_resultant_length)
            kappamu_light_posterior[i] = kappamu_light_fit
        except RuntimeError:
            # Handle cases where the MLE optimizer fails (e.g., if all mu's are identical)
            # Assigning a high kappa value, or skipping the draw might be necessary.
            # Here we assign a NaN, which will be filtered later.
            # kappamu_light_posterior[i] = np.nan
            kappamu_light_posterior[i] = 100#high enough

        kappamu_delta_posterior[i] = kappamu_light_posterior[i] -kappamu_intercept_posterior[i] #change in kappa_mu

    # --- 2.5. Summarize the Posterior Distribution of second-level kappa ---
    # Filter out any NaNs if the optimizer failed on certain draws
    kappamu_intercept_posterior = kappamu_intercept_posterior[~np.isnan(kappamu_intercept_posterior)]
    kappamu_light_posterior = kappamu_light_posterior[~np.isnan(kappamu_light_posterior)]

    # Convert the array to an ArviZ InferenceData object for easy summary
    # We need to reshape it back to (n_chain, n_draws) for ArviZ, though it's flat now.
    # For simplicity, we'll use az.summary on the flat array directly.
    # (1, n) so arviz 1.x can read the flat arrays under its default
    # sample_dims = ("chain", "draw").
    kappamu_posterior_idata = {"kappa_mu_intercept": kappamu_intercept_posterior[None, :],
                               "kappa_mu_light": kappamu_light_posterior[None, :],
                               "kappa_mu_delta": kappamu_delta_posterior[None, :],
                               }

    if verbose:
        print("\n--- Summary of Kappa_mu (Light Condition) ---")
        print("This represents the posterior distribution of the concentration of individual mu's.")

    return {
        "id_data": kappamu_posterior_idata,
        "kappamu_intercept_posterior": kappamu_intercept_posterior,
        "kappamu_light_posterior": kappamu_light_posterior,
        "kappamu_delta_posterior": kappamu_delta_posterior,
    }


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
    post = idata_treat.posterior
    mu_intercept = _stack_1d(post, "Intercept")
    mu_light_fx  = _stack_1d(post, "Light") if "Light" in post.data_vars else np.zeros_like(mu_intercept)
    mu_pop_off_draw = circ_mod(mu_intercept)
    mu_pop_on_draw  = circ_mod(mu_intercept + mu_light_fx)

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


def condition_group_log_likelihood(idata, df, *, n_nodes=48, backend=None, chunk=2000):
    """Each beetle's log-likelihood under the treatment model, with all four
    of its offsets integrated out. Returns ``(ll, labels)``, ``ll`` (draws,
    beetles).

    Given the two concentration offsets, the light-off and light-on direction
    offsets act on disjoint exits and each integrates in closed form,
    ``int prod_j VM(y_j | mu_j + u, k_j) VM(u | 0, k) du
    = I0(|k + sum_j k_j exp(i(y_j - mu_j))|) / (I0(k) prod_j 2 pi I0(k_j))``.
    The concentration offsets (Normal) are integrated by tensor
    Gauss-Hermite quadrature with ``n_nodes`` per dimension: on the baseline
    model 48 nodes agree with the library's adaptive rule to 0.014 ELPD and
    96 to 0.0003 (jgraving/unwrap#523). ``backend`` is ``"jax"`` (default
    when installed, on a GPU if there is one) or ``"numpy"``.
    """
    xp, li0, sp, lse = _array_module(backend or _default_backend())
    y = df["HeadingRadians"].to_numpy(float)
    x = df["Light"].to_numpy(float)
    groups = df["Individual"].astype(str).to_numpy()
    labels = np.unique(groups)
    mu = _flat(idata, "Intercept")[:, None] + _flat(idata, "Light")[:, None] * x[None, :]
    eta = (_flat(idata, "kappa_Intercept")[:, None]
           + _flat(idata, "kappa_Light")[:, None] * x[None, :])
    blocks = [(_flat(idata, KAPPA_OFF), x == 0), (_flat(idata, KAPPA_ON), x == 1)]
    effects = [(_flat(idata, "kappa_1|Individual_sigma"), np.ones_like(x)),
               (_flat(idata, "kappa_Light|Individual_sigma"), x)]
    nodes, logw = _gauss_hermite(n_nodes, len(effects))
    log2pi = float(np.log(2 * np.pi))

    def one(rows, s):
        e = xp.asarray(eta[s][:, None, rows])  # (draws, nodes, exits)
        for (sig, xe), z in zip(effects, nodes):
            e = e + (xp.asarray(sig[s])[:, None, None] * xp.asarray(z)[None, :, None]
                     * xp.asarray(xe[rows])[None, None, :])
        k = sp(e)
        d = xp.asarray((y[rows] - mu[s][:, rows])[:, None, :])
        total = 0.0
        for kb, mask in blocks:
            sel = np.flatnonzero(mask[rows])
            if sel.size == 0:
                continue
            kk, dd = k[..., sel], d[..., sel]
            kb_s = xp.asarray(kb[s])[:, None]
            C = kb_s + xp.sum(kk * xp.cos(dd), axis=-1)
            Sn = xp.sum(kk * xp.sin(dd), axis=-1)
            total = total + (li0(xp.sqrt(C * C + Sn * Sn)) - li0(kb_s)
                             - xp.sum(log2pi + li0(kk), axis=-1))
        return np.asarray(lse(total + xp.asarray(logw)[None, :], axis=1))

    S = mu.shape[0]
    out = np.empty((S, labels.size))
    for g, lab in enumerate(labels):
        rows = np.flatnonzero(groups == lab)
        for s0 in range(0, S, chunk):
            s = slice(s0, min(S, s0 + chunk))
            out[s, g] = one(rows, s)
    return out, labels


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


def loio_light(idata, df, *, n_grid=32, n_nodes=8, backend=None):
    """PSIS LOIO of a light model: the treatment model
    (:func:`condition_group_log_likelihood`) or the additive model
    (:func:`light_group_log_likelihood`, with ``n_grid`` and ``n_nodes``)."""
    if per_condition(idata.posterior):
        ll, labels = condition_group_log_likelihood(idata, df, backend=backend)
    else:
        ll, labels = light_group_log_likelihood(idata, df, n_grid=n_grid, n_nodes=n_nodes,
                                                backend=backend)
    return _group_loo(idata, ll, labels)


def loio_comparison(idata_baseline, idata_treat, df, *, idata_additive=None, **kw):
    """LOIO ELPD of the models, ranked with paired differences across
    beetles. With ``idata_additive``, the additive-offsets model is scored
    too. Returns ``(table, results)``; the treatment model comes first in
    ``results``."""
    results = {"Treatment (direction and concentration)": loio_light(idata_treat, df, **kw)}
    if idata_additive is not None:
        results["Additive direction offsets"] = loio_light(idata_additive, df, **kw)
    results["No treatment (baseline)"] = loio_baseline(idata_baseline, df)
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
    direction = (["off|Individual", "on|Individual"] if per_condition(idata.posterior)
                 else ["1|Individual", "Light|Individual"])
    summary = circular_summary(
        idata,
        var_names=[*direction, "kappa_1|Individual", "kappa_Light|Individual"],
        circ_var_names=direction)
    return (summary
            .groupby(summary.index.str.replace(r"\[.*\]$", "", regex=True), sort=False)
            .agg(n=("r_hat", "size"), max_r_hat=("r_hat", "max"),
                 min_ess_bulk=("ess_bulk", "min"), min_ess_tail=("ess_tail", "min")))
