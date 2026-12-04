"""Regenerate the figures for docs/bayes-basics.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python tools/draw_bayes_basics.py

Four beetle headings (35°, 55°, 75°, 95°, compass bearings clockwise from a
cue at 0°) update a von Mises prior on the mean direction. The heading
concentration is fixed at 2, so the posterior is exactly von Mises: its
vector is the prior vector plus 2 times the sum of the heading unit vectors.
Intervals are 90% highest density intervals (HDIs).
"""

import numpy as np
from scipy.stats import vonmises

import matplotlib.pyplot as plt
from docs_figure_style import (
    HDI_PROB, INK, MUTED, PRIOR, RULE, RUST, SHADE_ALPHA, TEAL, VIOLET, deg,
    degree_ticks, figure_style, save,
)

OBSERVATIONS = np.array([35, 55, 75, 95])
PRIOR_CENTER = 0
PRIOR_STRENGTH = 2
HEADING_KAPPA = 2
GRID_DEG = np.linspace(-180, 180, 1441)[:-1]
GRID = np.deg2rad(GRID_DEG)
STEP = GRID[1] - GRID[0]


def resultant(prior_strength=PRIOR_STRENGTH):
    data = HEADING_KAPPA * np.exp(1j * np.deg2rad(OBSERVATIONS)).sum()
    prior = prior_strength * np.exp(1j * np.deg2rad(PRIOR_CENTER))
    return prior, data, prior + data


def vm(vector):
    """Density on the grid for a von Mises given as a complex resultant."""
    return vonmises.pdf(GRID, abs(vector), loc=np.angle(vector))


def predictive(posterior_density):
    """Posterior predictive density of one new heading (circular convolution)."""
    kernel = vonmises.pdf(GRID, HEADING_KAPPA)
    f = np.fft.ifft(np.fft.fft(posterior_density) * np.fft.fft(np.fft.ifftshift(kernel))).real
    return f * STEP


def hdi(density, prob=HDI_PROB):
    """Highest-density region on the circular grid, returned as (start, end) degrees.

    The densities here are unimodal, so the region is one arc.
    """
    order = np.argsort(density)[::-1]
    mass = np.cumsum(density[order]) * STEP
    keep = np.zeros(density.size, bool)
    keep[order[: np.searchsorted(mass, prob) + 1]] = True
    # Rotate so the arc does not straddle the array ends, then read its ends.
    shift = np.argmin(keep) if keep[0] and keep[-1] else 0
    rolled = np.roll(keep, -shift)
    idx = np.flatnonzero(rolled)
    start, end = GRID_DEG[(idx[0] + shift) % keep.size], GRID_DEG[(idx[-1] + shift) % keep.size]
    return start, end


def wrap_deg(a):
    return (np.asarray(a) + 180) % 360 - 180


def compass(ax, labels=True):
    """Compass bearings: zero at the top, clockwise."""
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_xticks(np.deg2rad([0, 90, 180, 270]),
                  ["0° cue", "90°", "180°", "−90°"] if labels else [])
    ax.tick_params(axis="x", pad=-1, labelsize=9.5, labelcolor=MUTED)
    ax.set_yticks([])
    ax.grid(color=RULE, lw=0.7)
    ax.spines["polar"].set_color(RULE)


def density_axis(ax, ylabel="Density per radian"):
    ax.set(xlim=(-90, 180), xlabel="Mean direction (compass bearing)", ylabel=ylabel)
    degree_ticks(ax, ticks=(-90, -45, 0, 45, 90, 135, 180))
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", color=RULE, lw=0.6)


def rug(ax, y=0.0, color=TEAL, size=60):
    ax.scatter(OBSERVATIONS, np.full(OBSERVATIONS.size, y), marker="|", s=size, lw=2,
               color=color, zorder=5, clip_on=False)


def hdi_arc(ax, center_deg, interval, radius, color, lw=5):
    lo, hi = interval
    span = wrap_deg(hi - lo) % 360
    arc = np.deg2rad(lo + np.linspace(0, span, 120))
    ax.plot(arc, np.full_like(arc, radius), color=color, lw=lw, solid_capstyle="butt")


def update():
    prior_v, data_v, post_v = resultant()
    prior, post = vm(prior_v), vm(post_v)
    likelihood = vm(data_v)  # normalized likelihood: von Mises in the mean
    post_hdi = hdi(post)
    fig = plt.figure(figsize=(7.8, 3.3), layout="constrained")
    left = fig.add_subplot(1, 2, 1, projection="polar")
    right = fig.add_subplot(1, 2, 2)
    fig.get_layout_engine().set(wspace=0.04)
    # Compass view: data, prior centre, posterior mean and 90% HDI arc.
    compass(left)
    left.set_ylim(0, 1.08)
    obs = np.deg2rad(OBSERVATIONS)
    left.scatter(obs, np.ones_like(obs), color=TEAL, s=40, zorder=5, label="Observed headings")
    left.plot([0, 0], [0, 0.95], color=PRIOR, ls="--", lw=1.6, label="Prior centre")
    hdi_arc(left, np.angle(post_v, deg=True), post_hdi, 0.72, VIOLET)
    left.annotate("", xy=(np.angle(post_v), 0.72), xytext=(0, 0),
                  arrowprops=dict(arrowstyle="-|>", color=VIOLET, lw=2.2, mutation_scale=12,
                                  shrinkA=0, shrinkB=0))
    left.set_title("Headings and the posterior mean", loc="center", size=11, pad=16)
    left.text(np.deg2rad(205), 0.58,
              f"posterior mean {deg(np.angle(post_v, deg=True))}\n"
              f"90% HDI {deg(post_hdi[0])} to {deg(post_hdi[1])}",
              color=VIOLET, size=9, ha="center", va="center")
    # Density view.
    curves = (
        (prior, PRIOR, "--", "Prior"),
        (likelihood, RUST, "-", "Likelihood (scaled)"),
        (post, VIOLET, "-", "Posterior"),
    )
    for density, color, ls, label in curves:
        right.plot(GRID_DEG, density, color=color, ls=ls, lw=2.1, label=label)
    inside = (GRID_DEG >= post_hdi[0]) & (GRID_DEG <= post_hdi[1])
    right.fill_between(GRID_DEG, 0, post, where=inside, color=VIOLET, alpha=SHADE_ALPHA, lw=0)
    density_axis(right)
    rug(right)
    right.set_title("Posterior: prior × likelihood, rescaled", size=11)
    right.legend(loc="upper left", fontsize=9, handlelength=1.8)
    save(fig, "bayes-heading-update", "Updating a prior on the mean heading with four headings",
         f"Four headings at 35°, 55°, 75° and 95°. The prior is centred on the cue at 0°, "
         f"the scaled likelihood peaks at {np.angle(data_v, deg=True):.0f}°, and the posterior "
         f"peaks between them at {np.angle(post_v, deg=True):.0f}° with a 90% highest density "
         f"interval from {post_hdi[0]:.0f}° to {post_hdi[1]:.0f}°.")
    return post_v


def vector_sum():
    """Tip-to-tail: prior arrow plus one arrow per heading gives the posterior direction."""
    prior_v, data_v, post_v = resultant()
    fig, ax = plt.subplots(figsize=(4.4, 4.0), layout="constrained")

    def xy(z):  # compass: bearing clockwise from up -> (east, north)
        return z.imag, z.real

    def arrow(start, end, color, lw=2.0, ls="-"):
        ax.annotate("", xy=xy(end), xytext=xy(start),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, ls=ls,
                                    mutation_scale=12, shrinkA=0, shrinkB=0))

    tip = prior_v
    arrow(0, prior_v, PRIOR, 2.4)
    for heading in OBSERVATIONS:
        step = HEADING_KAPPA * np.exp(1j * np.deg2rad(heading))
        arrow(tip, tip + step, TEAL)
        tip = tip + step
    arrow(0, data_v, RUST, 1.4, "--")
    arrow(0, post_v, VIOLET, 2.8)
    perp = np.exp(1j * (np.angle(post_v) - np.pi / 2))  # up and to the left on the page
    ax.text(-0.2, 1.0, "prior\n(length 2)", color=PRIOR, size=9, ha="right", va="center")
    ax.text(1.2, 5.4, "four headings\n(length 2 each)", color=TEAL, size=9, ha="center",
            va="center")
    ax.text(*xy(post_v * 0.42 + 0.75 * perp), f"posterior {deg(np.angle(post_v, deg=True))}",
            color=VIOLET, size=9.5, ha="center", va="center", weight="bold",
            rotation=90 - np.angle(post_v, deg=True), rotation_mode="anchor")
    ax.text(*xy(data_v - 0.55), f"data alone {deg(np.angle(data_v, deg=True))}", color=RUST,
            size=9, ha="center", va="top")
    ax.set_aspect("equal")
    ax.set(xlim=(-2.0, 8.0), ylim=(-0.6, 6.6))
    ax.axis("off")
    ax.plot([0, 0], [-0.4, 6.2], color=RULE, lw=0.8, zorder=0)
    ax.text(0, 6.3, "0° cue", ha="center", va="bottom", color=MUTED, size=9)
    ax.plot([-0.4, 7.6], [0, 0], color=RULE, lw=0.8, zorder=0)
    ax.text(7.7, 0, "90°", ha="left", va="center", color=MUTED, size=9)
    save(fig, "bayes-vector-sum", "Adding the prior and data vectors",
         "A grey prior arrow of length 2 points at the cue. Four teal arrows of length 2 "
         f"follow tip to tail at 35°, 55°, 75° and 95°. The violet sum points at "
         f"{np.angle(post_v, deg=True):.0f}°, while the data alone point at "
         f"{np.angle(data_v, deg=True):.0f}°.")


def prior_strength():
    strengths = ((0, "#9aa6a3"), (2, VIOLET), (8, "#2c2350"))
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(6.4, 3.9), height_ratios=[2.4, 1], sharex=True, layout="constrained",
    )
    for row, (strength, color) in enumerate(strengths):
        _, _, post_v = resultant(strength)
        density = vm(post_v)
        lo, hi = hdi(density)
        center = np.angle(post_v, deg=True)
        label = f"prior strength {strength}" + (" (flat prior)" if strength == 0 else "")
        top.plot(GRID_DEG, density, color=color, lw=2.1, label=label)
        y = 2 - row
        bottom.plot([lo, hi], [y, y], color=color, lw=4, solid_capstyle="butt")
        bottom.scatter(center, y, color="white", edgecolor=color, s=36, lw=1.8, zorder=4)
        bottom.text(hi + 4, y, f"{deg(center)}  ({deg(lo)} to {deg(hi)})", va="center",
                    size=9, color=color)
    rug(top)
    top.axvline(0, color=PRIOR, ls=":", lw=1.2)
    top.set(ylabel="Posterior density", ylim=(0, None))
    top.grid(axis="y", color=RULE, lw=0.6)
    top.legend(loc="upper right", fontsize=9)
    top.set_title("Stronger priors pull the posterior toward the cue", size=11)
    bottom.set(ylim=(-0.6, 2.6), yticks=[], xlabel="Mean direction (compass bearing)")
    bottom.spines["left"].set_visible(False)
    bottom.text(-88, 2.55, "Posterior mean and 90% HDI", size=9, color=MUTED, va="bottom")
    bottom.set_xlim(-90, 180)
    degree_ticks(bottom, ticks=(-90, -45, 0, 45, 90, 135, 180))
    save(fig, "bayes-prior-strength", "Posterior mean direction under three prior strengths",
         "With a flat prior the posterior peaks at 65°. A prior of strength 2 centred on the "
         "cue moves it to 53°, and a prior of strength 8 moves it to 31°, while the "
         "90% highest density intervals narrow.")


def prediction(post_v):
    post = vm(post_v)
    pred = predictive(post)
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(6.4, 3.9), height_ratios=[2.4, 1], sharex=True, layout="constrained",
    )
    rows = ((post, VIOLET, "Mean direction (posterior)"),
            (pred, TEAL, "Next beetle's heading (posterior predictive)"))
    for row, (density, color, label) in enumerate(rows):
        lo, hi = hdi(density)
        top.plot(GRID_DEG, density, color=color, lw=2.2, label=label)
        top.fill_between(GRID_DEG, 0, density, where=(GRID_DEG >= lo) & (GRID_DEG <= hi),
                         color=color, alpha=SHADE_ALPHA, lw=0)
        y = 1 - row
        bottom.plot([lo, hi], [y, y], color=color, lw=4, solid_capstyle="butt")
        bottom.text(hi + 4 if hi < 150 else lo - 4, y, f"90% HDI {deg(lo)} to {deg(hi)}",
                    va="center", ha="left" if hi < 150 else "right", size=9, color=color)
    rug(top)
    top.set(ylabel="Density per radian", ylim=(0, None), xlim=(-180, 180))
    top.grid(axis="y", color=RULE, lw=0.6)
    top.legend(loc="upper left", fontsize=9)
    bottom.set(ylim=(-0.6, 1.6), yticks=[], xlabel="Compass bearing")
    bottom.spines["left"].set_visible(False)
    degree_ticks(bottom)
    save(fig, "bayes-heading-prediction", "Uncertainty in the mean versus a new heading",
         "The posterior for the mean direction is narrow and centred near 53°. The posterior "
         "predictive density for the next beetle's heading has the same centre but is much "
         "wider, because it adds the variation among individual headings.")


def mrl(samples):
    return np.abs(np.exp(1j * samples).mean(axis=-1))


def predictive_check(post_v):
    rng = np.random.default_rng(4)
    draws = 20000
    n = OBSERVATIONS.size
    prior_mu = vonmises.rvs(PRIOR_STRENGTH, size=draws, random_state=rng)
    post_mu = vonmises.rvs(abs(post_v), loc=np.angle(post_v), size=draws, random_state=rng)
    sims = {}
    for name, mu in (("prior", prior_mu), ("posterior", post_mu)):
        sims[name] = np.exp(1j * (mu[:, None] + vonmises.rvs(
            HEADING_KAPPA, size=(draws, n), random_state=rng))).mean(axis=1)
    obs_vector = np.exp(1j * np.deg2rad(OBSERVATIONS)).mean()
    observed_mean, observed = np.angle(obs_vector, deg=True), abs(obs_vector)
    share = (np.abs(sims["posterior"]) >= observed).mean()
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.8, 3.0), layout="constrained")
    bins = np.linspace(-180, 180, 49)
    left.hist(np.angle(sims["prior"], deg=True), bins=bins, density=True, histtype="step",
              color=PRIOR, lw=1.8, ls="--", label="Prior predictive")
    left.hist(np.angle(sims["posterior"], deg=True), bins=bins, density=True, color=TEAL,
              alpha=0.4, lw=0, label="Posterior predictive")
    left.axvline(observed_mean, color=INK, lw=2)
    left.text(observed_mean + 6, left.get_ylim()[1] * 0.97, f"observed\n{deg(observed_mean)}",
              ha="left", va="top", size=9, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
    left.set(xlim=(-180, 180), xlabel="Circular mean of four headings", ylabel="Density",
             yticks=[])
    left.spines["left"].set_visible(False)
    degree_ticks(left)
    left.legend(loc="upper left", fontsize=9)
    left.set_title("Where do the four headings point?", size=11)
    bins = np.linspace(0, 1, 41)
    right.hist(np.abs(sims["posterior"]), bins=bins, density=True, color=TEAL, alpha=0.4, lw=0)
    right.axvline(observed, color=INK, lw=2)
    right.text(observed - 0.02, right.get_ylim()[1] * 0.6,
               f"observed {observed:.2f}\n{share:.0%} of simulated\nsets are as tight",
               ha="right", va="top", size=9, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
    right.set(xlim=(0, 1), xlabel="MRL of four headings", yticks=[])
    right.spines["left"].set_visible(False)
    right.set_title("How tightly do they cluster?", size=11)
    save(fig, "bayes-predictive-check", "Comparing simulated sets of four headings with the data",
         f"Left: circular means of four headings simulated from the prior spread around the "
         f"cue, while posterior simulations centre near 53°; the observed mean of "
         f"{observed_mean:.0f}° lies well inside them. Right: the observed MRL of "
         f"{observed:.2f} sits in the upper tail of the posterior simulations; {share:.0%} are "
         f"at least as tight.")
    return observed, share


def main():
    with figure_style():
        post_v = update()
        vector_sum()
        prior_strength()
        prediction(post_v)
        observed, share = predictive_check(post_v)
    _, data_v, post_v = resultant()
    print(f"likelihood peak {np.angle(data_v, deg=True):.1f}, posterior {np.angle(post_v, deg=True):.1f} "
          f"kappa {abs(post_v):.2f}, HDI {hdi(vm(post_v))}, predictive HDI {hdi(predictive(vm(post_v)))}")
    for s in (0, 2, 8):
        _, _, v = resultant(s)
        print(s, round(np.angle(v, deg=True), 1), hdi(vm(v)))
    print(f"observed MRL {observed:.3f}, posterior share {share:.3f}")


if __name__ == "__main__":
    main()
