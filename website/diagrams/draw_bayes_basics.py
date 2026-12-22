"""Regenerate the figures for docs/bayes-basics.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_bayes_basics.py

Ten beetle headings (compass bearings clockwise from a cue at 0°) are
modelled as von Mises with unknown mean direction μ and concentration κ.
The priors follow the paper's worked regression:

    μ ~ VonMises(0, 1)                      weakly centred on the cue
    κ = softplus(η),  η ~ Normal(inverse_softplus(2), 1)

Prior, likelihood and posterior are computed exactly on a (μ, κ) grid, so no
sampler is involved. They are functions of the parameters, so they are drawn
in parameter space: jointly with μ as the angle and κ as the radius (κ = 0 on
the inner ring, so the plot has no fisheye centre), then μ alone as a ring
plot and κ alone on a line. Headings, and distributions over headings, are
drawn on separate circles. Intervals are 90% highest density intervals.
"""

import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.special import i0e
from scipy.stats import norm, vonmises

import matplotlib.pyplot as plt
from docs_figure_style import (
    AMBER, AMBER_TEXT, BASE, BLUE, DATA, FAINT, FILL_ALPHA, GREY, HDI_PROB, INK, MUTED,
    PAPER, THETA, deg, figure_style, hdi_arc, hdi_grid, radial_tick, rim_points, ring_axes,
    ring_curve, ring_legend, save,
)

HEADINGS = np.array([-6, -1, 21, 24, 40, 55, 55, 64, 70, 126])
MU_PRIOR_KAPPA = 1.0
ETA_CENTER, ETA_SD = np.log(np.expm1(2.0)), 1.0
CUE_LABELS = ("0° cue", "90°", "180°", "−90°")

# Parameter grid: μ in one-degree cells, κ from 0.02 to 12.
MU = np.deg2rad(np.arange(-180, 180, 1.0))
KAPPA = np.linspace(0.02, 12, 600)
DMU, DK = MU[1] - MU[0], KAPPA[1] - KAPPA[0]
K_MAX = 8.0  # κ shown at the rim of the joint plots
K_TEXT = {"prior": GREY, "likelihood": AMBER, "posterior": BLUE}
TEXT = {"prior": MUTED, "likelihood": AMBER_TEXT, "posterior": BLUE}


def kappa_radius(k):
    return BASE + np.asarray(k) / K_MAX


def log_vm(y, mu, kappa):
    return kappa * (np.cos(y - mu) - 1) - np.log(2 * np.pi * i0e(kappa))


def kappa_prior(k):
    eta = np.log(np.expm1(k))
    return norm.pdf(eta, ETA_CENTER, ETA_SD) / -np.expm1(-k)  # |dη/dκ| = 1 / (1 − e^−κ)


def grids():
    """Prior, likelihood (scaled to sum to one) and posterior on the (μ, κ) grid."""
    m, k = np.meshgrid(MU, KAPPA, indexing="ij")
    log_prior = vonmises.logpdf(m, MU_PRIOR_KAPPA) + np.log(kappa_prior(k))
    log_lik = sum(log_vm(v, m, k) for v in np.deg2rad(HEADINGS))
    out = {}
    for name, logw in (("prior", log_prior), ("likelihood", log_lik),
                       ("posterior", log_prior + log_lik)):
        w = np.exp(logw - logw.max())
        out[name] = w / w.sum()
    return out


def draws(weights, n, rng):
    flat = rng.choice(weights.size, size=n, p=weights.ravel())
    i, j = np.unravel_index(flat, weights.shape)
    mu = MU[i] + rng.uniform(-0.5, 0.5, n) * DMU
    kappa = KAPPA[j] + rng.uniform(-0.5, 0.5, n) * DK
    return mu, np.clip(kappa, 1e-3, None)


def hdr_level(weights, prob=HDI_PROB):
    w = np.sort(weights.ravel())[::-1]
    return w[np.searchsorted(np.cumsum(w), prob)]


def linear_hdi(x, density, prob=HDI_PROB):
    w = density / density.sum()
    order = np.argsort(w)[::-1]
    keep = order[: np.searchsorted(np.cumsum(w[order]), prob) + 1]
    return x[keep].min(), x[keep].max()


def mu_marginal(weights):
    """Density of μ on THETA (per radian), summing over κ."""
    return np.interp(THETA, MU, weights.sum(axis=1) / DMU, period=2 * np.pi)


def kappa_marginal(weights):
    return weights.sum(axis=0) / DK


def caption(ax, text, color=INK, y=-0.05):
    ax.text(0.5, y, text, transform=ax.transAxes, ha="center", va="top", size=9,
            color=color, linespacing=1.35)


def joint_axes(fig, spec, labels=True):
    ax = ring_axes(fig, spec, rim=kappa_radius(K_MAX), labels=CUE_LABELS, label_size=8)
    t = np.linspace(0, 2 * np.pi, 361)
    for k in (2, 4, 6):
        ax.plot(t, np.full_like(t, kappa_radius(k)), color=FAINT, lw=0.8, zorder=0)
    if labels:
        for k in (0, 4, 8):
            ax.text(np.deg2rad(-135), kappa_radius(k), f"κ = {k}" if k == 8 else str(k),
                    size=7, color=MUTED, ha="center", va="center", zorder=9,
                    bbox=dict(fc=PAPER, ec="none", pad=0.3))
    return ax


def joint_surface(ax, weights, color, rng, n=1200):
    mu, kappa = draws(weights, n, rng)
    keep = kappa <= K_MAX
    ax.scatter(mu[keep], kappa_radius(kappa[keep]), s=2.5, color=color, alpha=0.35, lw=0,
               zorder=3)
    m, r = np.meshgrid(np.append(MU, MU[0] + 2 * np.pi), kappa_radius(KAPPA), indexing="ij")
    w = np.vstack([weights, weights[:1]])
    ax.contour(m, r, w, levels=[hdr_level(weights)], colors=[color], linewidths=1.2, zorder=4)


NAMES = ("prior", "likelihood", "posterior")


def data_panel(fig, spec):
    ax = ring_axes(fig, spec, rim=2.0, labels=CUE_LABELS, label_size=8)
    rim_points(ax, HEADINGS, s=34)
    z = np.exp(1j * np.deg2rad(HEADINGS)).mean()
    ax.set_title("Data", y=1.12)
    caption(ax, f"ten headings\nmean {deg(np.angle(z, deg=True))}, MRL {abs(z):.2f}",
            color=DATA)


def joint_panel(fig, spec, name, weights, rng, labels):
    ax = joint_axes(fig, spec, labels=labels)
    joint_surface(ax, weights, K_TEXT[name], rng)
    ax.set_title(name.capitalize(), y=1.12)
    caption(ax, {"prior": "angle μ, radius κ\n(κ = 0 on the inner ring)",
                 "likelihood": "how well each (μ, κ)\nexplains the ten headings",
                 "posterior": "prior × likelihood,\nrescaled"}[name], color=TEXT[name])


def mu_panel(fig, spec, name, weights, peak):
    """μ alone; returns its axes and 90% HDI."""
    density = mu_marginal(weights)
    lo, hi = hdi_grid(density)
    ax = ring_axes(fig, spec, rim=2.12, labels=CUE_LABELS, label_size=8)
    ring_curve(ax, density, K_TEXT[name], scale=0.9 / peak)
    if name != "prior":
        hdi_arc(ax, lo, hi, 1.99, TEXT[name], lw=1.2)
        caption(ax, f"90% HDI {deg(lo)} to {deg(hi)}", color=TEXT[name])
    else:
        caption(ax, "weakly centered on the cue", color=TEXT[name])
    return ax, (lo, hi)


def kappa_panel(fig, spec, name, weights):
    """κ alone; returns its axes and 90% HDI."""
    density = kappa_marginal(weights)
    lo, hi = linear_hdi(KAPPA, density)
    ax = fig.add_subplot(spec)
    inside = (KAPPA >= lo) & (KAPPA <= hi)
    ax.fill_between(KAPPA, 0, density, where=inside, color=K_TEXT[name],
                    alpha=FILL_ALPHA + 0.05, lw=0)
    ax.plot(KAPPA, density, color=K_TEXT[name], lw=1.6)
    ax.set(xlim=(0, K_MAX), ylim=(0, density.max() * 1.15), yticks=[], xlabel="κ")
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_title(f"90% HDI {lo:.1f} to {hi:.1f}", loc="center", size=9,
                 weight="normal", color=TEXT[name], pad=4)
    return ax, (lo, hi)


def update_legend(fig, ncol=None):
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", color=GREY, alpha=0.7, markersize=3,
               label="Draws (prior, likelihood, posterior)"),
        Line2D([], [], color=INK, lw=1.2, label="90% highest density region"),
        Patch(facecolor=GREY, alpha=0.45, label="90% HDI"),
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=5, label="Headings"),
    ], ncol=ncol, y=0.0)


UPDATE_TITLE = "Prior, likelihood and posterior over mean direction and concentration"


def model_update(g, rng):
    """Rows: joint (μ, κ), μ alone, κ alone. Columns: data, prior, likelihood, posterior."""
    fig = plt.figure(figsize=(9.2, 7.6))
    gs = GridSpec(3, 4, figure=fig, left=0.06, right=0.99, top=0.93, bottom=0.1,
                  wspace=0.32, hspace=0.55, height_ratios=[1.15, 1, 0.62],
                  width_ratios=[0.95, 1, 1, 1])
    summary = {}
    data_panel(fig, gs[0, 0])
    mu_peak = max(mu_marginal(g[n]).max() for n in NAMES)
    for col, name in enumerate(NAMES, start=1):
        joint_panel(fig, gs[0, col], name, g[name], rng, labels=(col == 1))
        _, mu = mu_panel(fig, gs[1, col], name, g[name], mu_peak)
        _, kappa = kappa_panel(fig, gs[2, col], name, g[name])
        summary[name] = dict(mu=mu, kappa=kappa)
    # Row labels for the two marginal rows, in the empty data column.
    for row, text in ((1, "μ alone"), (2, "κ alone")):
        pos = gs[row, 1].get_position(fig)
        fig.text(pos.x0 - 0.04, pos.y0 + pos.height / 2, text, ha="right", va="center",
                 size=10.5, weight="bold", color=INK)
    for a, b, sym in ((1, 2, "×"), (2, 3, "→")):
        pa, pb = gs[0, a].get_position(fig), gs[0, b].get_position(fig)
        fig.text((pa.x1 + pb.x0) / 2, pa.y0 + pa.height / 2, sym, ha="center", va="center",
                 size=17, color=MUTED)
    update_legend(fig)
    save(fig, "bayes-update", UPDATE_TITLE,
         "A grid of panels. Top row: the ten headings on a circle, then the prior, the "
         "likelihood and the posterior over the mean direction μ (angle) and concentration κ "
         "(radius, κ = 0 on the inner ring). The prior spreads over the whole circle at low to "
         "moderate κ; the likelihood and posterior are compact regions near μ = 43° and κ "
         "between about 2 and 5. Middle row: μ alone as ring plots, narrowing from a broad "
         f"prior to a posterior 90% interval from {summary['posterior']['mu'][0]:.0f}° to "
         f"{summary['posterior']['mu'][1]:.0f}°. Bottom row: κ alone, with a posterior 90% "
         f"interval from {summary['posterior']['kappa'][0]:.1f} to "
         f"{summary['posterior']['kappa'][1]:.1f}.")
    return summary


def model_update_phone(g, rng):
    """The same panels for a narrow screen: the data, then one block per distribution."""
    fig = plt.figure(figsize=(3.7, 13.0))
    data = GridSpec(1, 1, figure=fig, left=0.26, right=0.74, top=0.965, bottom=0.835)
    data_panel(fig, data[0])
    mu_peak = max(mu_marginal(g[n]).max() for n in NAMES)
    for i, name in enumerate(NAMES):
        top = 0.755 - 0.238 * i
        left = GridSpec(1, 1, figure=fig, left=0.07, right=0.52, top=top - 0.02, bottom=top - 0.145)
        right = GridSpec(2, 1, figure=fig, left=0.62, right=0.97, top=top, bottom=top - 0.17,
                         height_ratios=[1.7, 1], hspace=0.95)
        joint_panel(fig, left[0], name, g[name], rng, labels=(i == 0))
        ax, _ = mu_panel(fig, right[0], name, g[name], mu_peak)
        ax.set_title("μ alone", y=1.12, size=10)
        ax, _ = kappa_panel(fig, right[1], name, g[name])
        ax.text(0.5, 1.36, "κ alone", transform=ax.transAxes, ha="center", va="bottom", size=10,
                weight="bold")
    update_legend(fig, ncol=1)
    save(fig, "bayes-update", UPDATE_TITLE,
         "The ten headings on a circle, then the prior, the likelihood and the posterior, one "
         "below the other. Each shows the mean direction μ and concentration κ together, then "
         "μ alone and κ alone. The posterior is narrower than the prior and sits near the "
         "headings.", phone=True)


def heading_curves(g, rng, n=40):
    """Each (μ, κ) draw is a whole distribution of headings."""
    fig = plt.figure(figsize=(6.2, 3.55))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.84, bottom=0.14, wspace=0.3)
    for i, (name, title) in enumerate((("prior", "Prior draws"), ("posterior", "Posterior draws"))):
        ax = ring_axes(fig, gs[i], rim=2.12, labels=CUE_LABELS)
        mu, kappa = draws(g[name], n, rng)
        for m, k in zip(mu, kappa):
            ax.plot(THETA, BASE + 0.85 * vonmises.pdf(THETA, k, loc=m), color=K_TEXT[name],
                    lw=0.7, alpha=0.5, zorder=3)
        rim_points(ax, HEADINGS)
        ax.set_title(title, y=1.1)
        caption(ax, f"{n} (μ, κ) draws, each drawn\nas its distribution of headings",
                color=TEXT[name])
    save(fig, "bayes-heading-curves", "Each parameter draw is a distribution of headings",
         f"Left: {n} prior draws of the mean direction and concentration, each drawn as a "
         f"von Mises density over headings, centered on all directions with varied widths. "
         f"Right: {n} posterior draws, all peaking near 43° with similar widths, matching the "
         f"ten observed headings on the rim.")


def predictive_density(weights, rng, n=4000):
    """Predictive density of one new heading: the average von Mises over (μ, κ) draws."""
    mu, kappa = draws(weights, n, rng)
    return vonmises.pdf(THETA[None, :], kappa[:, None], loc=mu[:, None]).mean(axis=0)


def prediction(g, rng):
    prior_pred = predictive_density(g["prior"], rng)
    post_pred = predictive_density(g["posterior"], rng)
    lo, hi = hdi_grid(post_pred)
    fig = plt.figure(figsize=(4.4, 3.9))
    gs = GridSpec(1, 1, figure=fig, left=0.04, right=0.96, top=0.86, bottom=0.2)
    ax = ring_axes(fig, gs[0], rim=2.12, labels=CUE_LABELS)
    ring_curve(ax, prior_pred, GREY, scale=1.3, fill=False, lw=1.2, ls=(0, (3, 2)))
    ring_curve(ax, post_pred, AMBER, scale=1.3)
    hdi_arc(ax, lo, hi, 1.98, AMBER_TEXT)
    rim_points(ax, HEADINGS)
    ax.set_title("Where will the next beetle go?", y=1.1)
    ring_legend(fig, [
        Line2D([], [], color=GREY, lw=1.2, ls=(0, (3, 2)), label="Prior predictive"),
        Patch(facecolor=AMBER, alpha=0.5, edgecolor=AMBER, label="Posterior predictive"),
        Line2D([], [], color=AMBER_TEXT, lw=1.4, label="90% HDI"),
    ], ncol=2, y=0.0)
    save(fig, "bayes-heading-prediction", "Predicting the next heading",
         f"A ring plot over headings. The prior predictive density is broad. The posterior "
         f"predictive density for the next beetle peaks near the observed headings, with a "
         f"90% highest density interval from {deg(lo)} to {deg(hi)}.")
    return lo, hi


def rose(ax, angles_rad, color, *, bins=36, scale=1.15, fill=True, lw=1.3, ls="-"):
    edges = np.linspace(-np.pi, np.pi, bins + 1)
    counts, _ = np.histogram(angles_rad, bins=edges)
    density = counts / counts.sum() / (edges[1] - edges[0])
    t = np.repeat(edges, 2)[1:-1]
    r = BASE + scale * np.repeat(density, 2)
    t, r = np.append(t, t[0]), np.append(r, r[0])
    if fill:
        ax.fill_between(t, BASE, r, color=color, alpha=FILL_ALPHA + 0.1, lw=0, zorder=2)
    ax.plot(t, r, color=color, lw=lw, ls=ls, zorder=3)


def predictive_check(g, rng, sets=20000):
    n = HEADINGS.size
    out = {}
    for name in ("prior", "posterior"):
        mu, kappa = draws(g[name], sets, rng)
        y = mu[:, None] + vonmises.rvs(kappa[:, None], size=(sets, n), random_state=rng)
        out[name] = np.exp(1j * y).mean(axis=1)
    z = np.exp(1j * np.deg2rad(HEADINGS)).mean()
    observed_mean, observed = np.angle(z, deg=True), abs(z)
    share = (np.abs(out["posterior"]) >= observed).mean()

    fig = plt.figure(figsize=(7.8, 3.5))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.84, bottom=0.24, wspace=0.2,
                  width_ratios=[1, 1.1])
    left = ring_axes(fig, gs[0], rim=2.12, labels=CUE_LABELS)
    rose(left, np.angle(out["prior"]), GREY, fill=False, lw=1.2, ls=(0, (3, 2)))
    rose(left, np.angle(out["posterior"]), BLUE)
    radial_tick(left, observed_mean, BASE, 2.12, INK, lw=1.4)
    rim_points(left, [observed_mean], INK, s=36)
    left.set_title("Circular mean of ten headings", y=1.1)

    right = fig.add_subplot(gs[1])
    right.set_box_aspect(0.78)
    bins = np.linspace(0, 1, 41)
    right.hist(np.abs(out["prior"]), bins=bins, density=True, histtype="step", color=GREY,
               lw=1.2, ls=(0, (3, 2)))
    right.hist(np.abs(out["posterior"]), bins=bins, density=True, color=BLUE,
               alpha=FILL_ALPHA + 0.1, lw=0)
    right.hist(np.abs(out["posterior"]), bins=bins, density=True, histtype="step", color=BLUE,
               lw=1.2)
    right.axvline(observed, color=INK, lw=1.4)
    right.text(observed - 0.025, right.get_ylim()[1] * 0.98,
               f"observed {observed:.2f}\n{share:.0%} of posterior\nsets are as tight",
               ha="right", va="top", size=9)
    right.set(xlim=(0, 1), xlabel="MRL of ten headings", ylabel="Density", yticks=[])
    right.set_title("How tightly they cluster", loc="center")
    ring_legend(fig, [
        Line2D([], [], color=GREY, lw=1.2, ls=(0, (3, 2)), label="Prior predictive"),
        Patch(facecolor=BLUE, alpha=0.5, edgecolor=BLUE, label="Posterior predictive"),
        Line2D([], [], color=INK, lw=1.4,
               label=f"Observed ({deg(observed_mean)}, MRL {observed:.2f})"),
    ], y=0.0)
    save(fig, "bayes-predictive-check", "Comparing simulated sets of ten headings with the data",
         f"Left, a ring histogram: circular means of ten headings simulated from the prior "
         f"spread around the whole circle, while posterior simulations cluster near the "
         f"observed mean of {observed_mean:.0f}°. Right: MRLs of simulated sets. The prior "
         f"allows anything from scattered to tight sets; posterior sets resemble the data, "
         f"and {share:.0%} are at least as tight as the observed MRL of {observed:.2f}.")
    return observed_mean, observed, share


def main():
    g = grids()
    rng = np.random.default_rng(2026)
    with figure_style():
        summary = model_update(g, rng)
        model_update_phone(g, np.random.default_rng(2026))  # leaves rng as it was
        heading_curves(g, rng)
        pred = prediction(g, rng)
        check = predictive_check(g, rng)
    post = g["posterior"]
    mu_mean = np.angle((np.exp(1j * MU) * post.sum(axis=1)).sum(), deg=True)
    k_mean = (KAPPA * kappa_marginal(post)).sum() * DK
    print("summary", summary)
    print(f"posterior mean mu {mu_mean:.1f}, kappa {k_mean:.2f}")
    print("predictive HDI", np.round(pred, 1))
    print("check: observed mean %.1f, MRL %.3f, share %.3f" % check)


if __name__ == "__main__":
    main()
