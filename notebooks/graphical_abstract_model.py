"""Reproducible circular-model example for the graphical abstract."""
from functools import lru_cache

import numpy as np
from scipy.special import i0e
from scipy.stats import gaussian_kde

from unwrap.circular import circ_mod, circular_rhat
from unwrap.link.numpy import softplus


SEED = 159
# Dot centres measured on the original panel's −180° to 180° axis.
REFERENCE_OBSERVED_DEG = (-76, -55, -55, -33, -33, -33, -12, -12,
                           10, 10, 10, 31, 31, 53, 53, 75)
# Bring the illustrative angles closer to their mean before fitting.
OBSERVED_SPREAD = 0.70
# Raises mean κ from 1.25 to 2.16 in the seeded prior draws.
PRIOR_MEAN = (0.0, 1.5)
PRIOR_SD = (3.5, 2.5)
BURN_IN = 600
N_DRAWS = 1000
TRACE_DRAWS = 400
MARKED_DRAWS_PER_CHAIN = 18
DISPLAY_DOTS_PER_ANGLE = 4
PRIOR_LINES = 36
POSTERIOR_LINES = 44
# A direction-only proposal improves within-turn mixing.
MU_STEP = 0.42
# Two concentration-only moves improve tail mixing at a fixed draw count.
KAPPA_UPDATES = 2
KAPPA_STEP = 1.6
# Chance per iteration of proposing a whole-turn jump in the direction
# predictor. Zero: the chains stay one turn apart, which is what panel C shows
# (seed 159: standard R-hat on unrolled draws 2.37, circular R-hat 1.00).
TURN_JUMP_PROB = 0.0

BLUE = "#0072b2"
POSTERIOR_MEAN_COLOR = "#075b91"
GRAY = "#6b7280"
INK = "#231f20"
GRID = "#d4d7d9"
POLAR_GUIDE_COLOR = "#b9bdc0"
POLAR_RING_WIDTH = 0.60
POLAR_SPOKE_WIDTH = 0.50
LABEL_SIZE = 7.0
LEGEND_SIZE = 6.1
CHAIN_COLORS = (("#973e08", "#d55e00", "#e98b43"),
                ("#804181", "#b65fa0", "#d486bc"))
OBSERVED_COLOR = "#3a3a3a"     # observations, as in the beetle figure
REFERENCE_COLOR = "#9e9e9e"    # the uniform reference (not data)
AXIS_COLOR = "#848484"
FAIL_COLOR = "#c0392b"
PASS_COLOR = "#2e7d32"
# Chains start one turn apart on the direction predictor. The likelihood is
# periodic in mu, so each chain stays on its own turn: the unrolled draws
# fail a standard R-hat (2.37) while circular and sin/cos diagnostics pass.
WRAP_BRANCHES = (-1, 0, 1)
RHAT_PASS = 1.01


def _parameters(eta):
    eta_mu, eta_kappa = np.moveaxis(eta, -1, 0)
    return circ_mod(eta_mu), softplus(eta_kappa)


def _density(theta, mu, kappa):
    kappa = kappa[..., None]
    return np.exp(kappa * (np.cos(theta - mu[..., None]) - 1.0)) / (
        2 * np.pi * i0e(kappa))


@lru_cache(maxsize=1)
def example():
    """Sample an intercept-only von Mises model on the real predictor scale."""
    prior_seed, *chain_seeds = np.random.SeedSequence(SEED).spawn(
        1 + len(WRAP_BRANCHES))
    rng = np.random.default_rng(prior_seed)
    observed = np.deg2rad(REFERENCE_OBSERVED_DEG)
    center = np.angle(np.exp(1j * observed).mean())
    observed = circ_mod(center + OBSERVED_SPREAD * circ_mod(observed - center))
    prior = rng.normal(loc=PRIOR_MEAN, scale=PRIOR_SD, size=(N_DRAWS, 2))
    resultant = np.exp(1j * observed).sum()

    def log_posterior(eta):
        mu, kappa = _parameters(eta)
        # Subtract κ before evaluating the log normalizer for stability.
        log_likelihood = kappa * (
            (resultant * np.exp(-1j * mu)).real - observed.size
        ) - observed.size * np.log(i0e(kappa))
        standardized = (eta - PRIOR_MEAN) / PRIOR_SD
        return log_likelihood - 0.5 * np.square(standardized).sum()

    posterior = np.empty((len(WRAP_BRANCHES), N_DRAWS, 2))
    for chain, (branch, seed) in enumerate(zip(WRAP_BRANCHES, chain_seeds)):
        rng = np.random.default_rng(seed)
        eta = np.array([2 * np.pi * branch, 0.0])
        logp = log_posterior(eta)
        for i in range(BURN_IN + N_DRAWS):
            proposal = eta + rng.normal(scale=(MU_STEP, 0.78))
            # Whole-turn jumps are off (TURN_JUMP_PROB = 0), so each chain
            # stays on its starting turn. The draw is kept so the seeded
            # stream, and the diagnostics quoted in the docs, are unchanged.
            if rng.random() < TURN_JUMP_PROB:
                proposal[0] += rng.choice((-2 * np.pi, 2 * np.pi))
            candidate = log_posterior(proposal)
            if np.log(rng.random()) < candidate - logp:
                eta, logp = proposal, candidate
            proposal = eta.copy()
            proposal[0] += rng.normal(scale=MU_STEP)
            candidate = log_posterior(proposal)
            if np.log(rng.random()) < candidate - logp:
                eta, logp = proposal, candidate
            for _ in range(KAPPA_UPDATES):
                proposal = eta.copy()
                proposal[1] += rng.normal(scale=KAPPA_STEP)
                candidate = log_posterior(proposal)
                if np.log(rng.random()) < candidate - logp:
                    eta, logp = proposal, candidate
            if i >= BURN_IN:
                posterior[chain, i - BURN_IN] = eta
    theta = np.linspace(-np.pi, np.pi, 361)
    prior_density = _density(theta, *_parameters(prior))
    posterior_density = _density(theta, *_parameters(posterior.reshape(-1, 2)))
    return theta, observed, posterior, prior_density, posterior_density


def _page_axes(fig, page, x, y, w, h, **kwargs):
    width, height = page
    return fig.add_axes([x / width, (height - y - h) / height,
                         w / width, h / height], **kwargs)


def _overlay(fig, page):
    """Transparent axes over the page, in points with y down from the top."""
    width, height = page
    ax = _page_axes(fig, page, 0, 0, width, height)
    ax.set(xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()
    return ax


def _display_observations(observed):
    """Spread copies of coincident angles for display without changing the fit."""
    rng = np.random.default_rng(SEED + 1)
    angles = np.repeat(observed, DISPLAY_DOTS_PER_ANGLE)
    offsets = np.clip(rng.normal(0, 6.5, angles.size), -14, 14)
    radii = rng.uniform(0.82, 0.91, angles.size)
    return angles + np.deg2rad(offsets), radii


# Panel B, in page points (y down): the predictive plot and its key sit above
# the code window, level with the sampling diagram.
PREDICTIVE_BOX = (270, 32, 63, 63)
PREDICTIVE_KEY = (337.0, 349.0, 352.5, (49.0, 57.7, 66.4))   # swatch x0, x1, text x, rows


def _predictive_plot(fig, page, family, theta, observed, prior, posterior, overlay):
    polar = _page_axes(fig, page, *PREDICTIVE_BOX, projection="polar")
    polar.set_theta_zero_location("N")
    polar.set_theta_direction(-1)
    polar.set_xticks([])
    polar.set_yticks([])
    polar.spines["polar"].set_color(POLAR_GUIDE_COLOR)
    polar.spines["polar"].set_linewidth(POLAR_RING_WIDTH)
    polar.set_title("Predictive density · vM(μ, κ)", fontfamily=family,
                    fontsize=LABEL_SIZE, color=INK, pad=2.5)

    # An additive radius keeps zero density on an inner circle rather than
    # at the origin. Both sets of draws use one radial scale.
    prior_lines = prior[np.linspace(0, len(prior) - 1, PRIOR_LINES, dtype=int)]
    posterior_lines = posterior[np.linspace(0, len(posterior) - 1, POSTERIOR_LINES,
                                           dtype=int)]
    scale = max(prior_lines.max(), posterior_lines.max())
    polar.set_ylim(0, 2.17)
    polar.plot(theta, np.ones_like(theta), color=POLAR_GUIDE_COLOR,
               lw=POLAR_RING_WIDTH)
    for angle in np.arange(4) * np.pi / 2:
        polar.plot([angle, angle], [1, 2.17], color=POLAR_GUIDE_COLOR,
                   lw=POLAR_SPOKE_WIDTH)
    for sample, color, opacity in ((prior_lines, GRAY, 0.20),
                                    (posterior_lines, BLUE, 0.28)):
        polar.plot(theta, 1 + sample.T / scale, color=color, alpha=opacity,
                   lw=0.40)
    uniform_radius = 1 + 1 / (2 * np.pi * scale)
    polar.plot(theta, np.full_like(theta, uniform_radius),
               color=REFERENCE_COLOR, lw=0.8, label="Uniform", zorder=3)
    polar.plot(theta, 1 + posterior.mean(axis=0) / scale,
               color=POSTERIOR_MEAN_COLOR, alpha=0.88, lw=0.85,
               label="Posterior mean", zorder=4)
    angles, radii = _display_observations(observed)
    polar.scatter(angles, radii, s=2.75, color=OBSERVED_COLOR, alpha=0.48,
                  edgecolors="none", zorder=5)

    # Unframed key in the same style as the keys in C and D.
    x0, x1, xt, rows = PREDICTIVE_KEY
    for y, label in zip(rows, ("Posterior", "Prior", "Data")):
        overlay.text(xt, y, label, fontfamily=family, fontsize=LEGEND_SIZE,
                     color=INK, ha="left", va="center")
    overlay.plot([x0, x1], [rows[0]] * 2, color=POSTERIOR_MEAN_COLOR, lw=1.2)
    overlay.plot([x0, x1], [rows[1]] * 2, color=GRAY, lw=0.8, alpha=0.7)
    overlay.scatter([(x0 + x1) / 2], [rows[2]], s=6, color=OBSERVED_COLOR,
                    edgecolors="none")


def _chain_turns(draws):
    """Overall circular mean, and each chain's draws scaled within its turn."""
    mu = draws[:, :TRACE_DRAWS, 0]
    center = np.angle(np.exp(1j * draws[:, :, 0]).mean())
    turns = np.round((mu.mean(axis=1) - center) / (2 * np.pi))
    residual = circ_mod(mu - center)
    scaled = (residual - residual.min()) / np.ptp(residual) - 0.5
    return center, turns, scaled


# Sampling diagram rows, in the diagram's own points (y down).
SAMPLING_ROWS = {"mu": 39, "kappa": 101, "divider": 67}
SAMPLING_HEADERS = ("Linear predictor", "Likelihood parameters")
MU_RING_RADII = (9.5, 14.5, 19.5)


def _sampling_diagram(fig, page, family, draws):
    """Unconstrained draws (left) mapped to the likelihood parameters (right)."""
    flow = _page_axes(fig, page, 389, 26, 207, 126)
    flow.set(xlim=(0, 207), ylim=(126, 0))
    flow.set_axis_off()
    trace_left, trace_right = 6, 86
    arrow_left, arrow_right = 92, 106
    support = 153                       # centre of the parameter column
    mu_y, kappa_y = SAMPLING_ROWS["mu"], SAMPLING_ROWS["kappa"]
    text = dict(fontfamily=family, color=INK, fontsize=LABEL_SIZE, ha="center")
    small = {**text, "fontsize": LEGEND_SIZE}
    trace_mid = (trace_left + trace_right) / 2
    flow.text(trace_mid, 8, SAMPLING_HEADERS[0], weight="bold", **text)
    flow.text(support, 8, SAMPLING_HEADERS[1], weight="bold", **text)
    divider = SAMPLING_ROWS["divider"]
    flow.plot([2, 204], [divider, divider], color=GRID, lw=0.55)

    def symbol(y, subscript):
        flow.text(trace_mid - 1.6, y, "η", **text)
        flow.text(trace_mid + 0.9, y + 1.6, subscript, fontfamily=family,
                  color=INK, fontsize=5.0, ha="left")

    def arrow(y):
        flow.annotate("", (arrow_right, y), (arrow_left, y), arrowprops={
            "arrowstyle": "->", "color": AXIS_COLOR, "lw": 0.8, "mutation_scale": 7})

    def cloud(x, y, color, size=6.0, alpha=0.45):
        flow.scatter(x, y, s=size, color=color, alpha=alpha, edgecolors="none",
                     zorder=4, clip_on=False)

    def mark(x, y, color):
        flow.scatter([x], [y], s=13, color=color, edgecolors="white",
                     linewidths=0.4, zorder=5, clip_on=False)

    x = np.linspace(trace_left, trace_right, TRACE_DRAWS)
    marked = np.linspace(0, TRACE_DRAWS - 1, MARKED_DRAWS_PER_CHAIN, dtype=int)
    samples = np.linspace(0, draws.shape[1] - 1, 40, dtype=int)

    # Direction: each chain's unconstrained draws stay on their own turn.
    # Within-turn variation is expanded on one common scale for display.
    _, turns, scaled = _chain_turns(draws)
    symbol(mu_y - 20, "μ")
    for color, turn, s in zip(CHAIN_COLORS[0], turns, scaled):
        y = mu_y - 10.5 * turn - 7 * s
        flow.plot(x, y, color=color, alpha=0.6, lw=0.45)
        cloud(x[marked], y[marked], color)
    arrow(mu_y)
    # The same draws as mean directions: one concentric ring per chain.
    circle = np.linspace(-np.pi, np.pi, 181)
    cy = mu_y - 3
    for color, chain, r in zip(CHAIN_COLORS[0], draws[:, samples, 0], MU_RING_RADII):
        flow.plot(support + r * np.sin(circle), cy - r * np.cos(circle),
                  color=GRID, lw=0.6, zorder=1)
        angle = circ_mod(chain)
        cloud(support + r * np.sin(angle), cy - r * np.cos(angle), color,
              size=9, alpha=0.55)
        mean = np.angle(np.exp(1j * chain).mean())
        mark(support + r * np.sin(mean), cy - r * np.cos(mean), color)
    flow.text(support, cy + MU_RING_RADII[-1] + 8.5, "−180° ≤ μ < 180°", **small)

    # Concentration: the chains agree; softplus maps them to positive values.
    eta = draws[:, :, 1]
    lo, hi = np.quantile(eta, (0.002, 0.998))
    symbol(kappa_y - 20, "κ")
    for color, chain in zip(CHAIN_COLORS[1], eta[:, :TRACE_DRAWS]):
        y = kappa_y + 9 - 18 * np.clip((chain - lo) / (hi - lo), -0.05, 1.05)
        flow.plot(x, y, color=color, alpha=0.45, lw=0.4)
        cloud(x[marked], y[marked], color, alpha=0.4)
    arrow(kappa_y)
    kappa = softplus(eta)
    top = np.quantile(kappa, 0.995)
    x0, x1 = support - 38, support + 38
    flow.annotate("", (x1 + 5, kappa_y), (x0, kappa_y), arrowprops={
        "arrowstyle": "->", "color": AXIS_COLOR, "lw": 0.7, "mutation_scale": 6})
    flow.plot([x0, x0], [kappa_y - 8, kappa_y + 8], color="#5f6368", lw=0.8)
    flow.text(x0, kappa_y + 15, "0", **small)
    for color, chain, y in zip(CHAIN_COLORS[1], kappa[:, samples],
                               (kappa_y - 5.5, kappa_y, kappa_y + 5.5)):
        cloud(x0 + (x1 - x0) * np.clip(chain / top, 0, 1), np.full(chain.shape, y),
              color, size=9, alpha=0.55)
        mark(x0 + (x1 - x0) * np.median(chain) / top, y, color)
    flow.text(support, kappa_y + 15, "κ > 0", **small)


def _rhat_label(ax, x, y, value, family):
    """Left-aligned 'R̂ = value' on a y-down axes; the hat is drawn (Arial has no U+0302)."""
    color = FAIL_COLOR if value > RHAT_PASS else PASS_COLOR
    style = dict(fontfamily=family, fontsize=LABEL_SIZE, va="baseline", ha="left",
                 color=color)
    letter = ax.text(x, y, "R", fontstyle="italic", **style)
    renderer = ax.figure.canvas.get_renderer()
    (left, _), (right, _) = ax.transData.inverted().transform(
        letter.get_window_extent(renderer))
    top = y - LABEL_SIZE * 0.86
    centre = (left + right) / 2 + 0.4
    ax.plot([centre - 1.5, centre, centre + 1.5], [top, top - 1.3, top],
            color=color, lw=0.55)
    ax.text(right, y, f" = {value:.2f}", **style)


# Panel C convergence column, in page points (y down).
CONVERGENCE_X, CONVERGENCE_HALF = 446, 19
CONVERGENCE_ROWS = (220, 266, 305)


def convergence_rhats(draws):
    """Standard R-hat on unrolled mu, circular R-hat on mu, standard R-hat on kappa."""
    import arviz as az

    mu = draws[:, :, 0]
    kappa = softplus(draws[:, :, 1])
    return float(az.rhat(mu)), float(circular_rhat(mu)), float(az.rhat(kappa))


def _convergence_check(overlay, family, draws):
    """What R-hat compares: spread between chains versus within each chain."""
    cx, half = CONVERGENCE_X, CONVERGENCE_HALF
    mu = draws[:, :, 0]
    kappa = softplus(draws[:, :, 1])
    center = np.angle(np.exp(1j * mu).mean())

    def fill(xs, ys, base, color):
        overlay.fill(np.r_[xs, xs[::-1]], np.r_[ys, np.full_like(xs, base)],
                     color=color, alpha=0.45, lw=0)
        overlay.plot(xs, ys, color=color, lw=0.7)

    # 1. mu unrolled on a line: the chains sit whole turns apart.
    base, height = CONVERGENCE_ROWS[0] + 8, 15
    grid = np.linspace(center - 3 * np.pi, center + 3 * np.pi, 900)
    xs = cx + half * (grid - center) / (3 * np.pi)
    densities = [gaussian_kde(chain)(grid) for chain in mu]
    peak = max(d.max() for d in densities)
    for color, density in zip(CHAIN_COLORS[0], densities):
        fill(xs, base - height * density / peak, base, color)
    overlay.plot([cx - half, cx + half], [base, base], color=AXIS_COLOR, lw=0.6)
    means = np.sort(mu.mean(axis=1))
    xa, xb = cx + half * (means[[0, -1]] - center) / (3 * np.pi)
    yb = base + 3.5
    overlay.plot([xa, xa, xb, xb], [yb - 1.5, yb, yb, yb - 1.5], color="#5f6368", lw=0.5)
    overlay.text(cx, yb + 6.2, "between chains", fontfamily=family,
                 fontsize=LEGEND_SIZE, color="#5f6368", ha="center")

    # 2. mu on the circle: the same chains overlap.
    cy, r0, h = CONVERGENCE_ROWS[1], 7, 5
    theta = np.linspace(-np.pi, np.pi, 361)
    for r in (r0, r0 + h + 1.5):
        overlay.plot(cx + r * np.sin(theta), cy - r * np.cos(theta),
                     color=POLAR_GUIDE_COLOR, lw=POLAR_RING_WIDTH)
    densities = [np.exp(12 * (np.cos(theta[:, None] - chain[None]) - 1)).mean(axis=1)
                 for chain in mu]
    peak = max(d.max() for d in densities)
    rx, ry = cx + r0 * np.sin(theta), cy - r0 * np.cos(theta)
    for color, density in zip(CHAIN_COLORS[0], densities):
        radius = r0 + h * density / peak
        px, py = cx + radius * np.sin(theta), cy - radius * np.cos(theta)
        overlay.fill(np.r_[px, rx[::-1]], np.r_[py, ry[::-1]], color=color,
                     alpha=0.45, lw=0)
        show = density / peak > 0.01
        overlay.plot(np.where(show, px, np.nan), np.where(show, py, np.nan),
                     color=color, lw=0.7)

    # 3. kappa on an ordinary line: a linear parameter, standard R-hat.
    base, height = CONVERGENCE_ROWS[2] + 8, 17
    top = np.quantile(kappa, 0.995)
    grid = np.linspace(0, top, 400)
    xs = cx - half + 2 * half * grid / top
    densities = [gaussian_kde(chain)(grid) for chain in kappa]
    peak = max(d.max() for d in densities)
    for color, density in zip(CHAIN_COLORS[1], densities):
        fill(xs, base - height * density / peak, base, color)
    overlay.plot([cx - half, cx + half], [base, base], color=AXIS_COLOR, lw=0.6)

    for y, value in zip(CONVERGENCE_ROWS, convergence_rhats(draws)):
        _rhat_label(overlay, cx + half + 5, y + 2.5, value, family)


def draw_model_example(fig, page, family):
    """Draw the fitted example: predictive plot, sampling diagram, R-hat check."""
    theta, observed, draws, prior, posterior = example()
    overlay = _overlay(fig, page)
    _predictive_plot(fig, page, family, theta, observed, prior, posterior, overlay)
    _sampling_diagram(fig, page, family, draws)
    _convergence_check(overlay, family, draws)
    return overlay
