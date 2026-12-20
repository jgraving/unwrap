"""Figure helpers for the beetle light-pollution notebook.

The notebook keeps the statistical work (loading the data, fitting the von Mises
GLM with ``bambi``/``unwrap``, and the post-hoc computations in
``posthoc``). This module holds the matplotlib "how": the palette,
polar grids, KDE rings, error bars, layout, and the export of the figures.
``plot_ppc`` additionally runs the PPC post-hoc statistics (via
``posthoc.ppc_bootstrap_stats``) internally, so its cell is a single
call.

Style and saving follow the shared house convention from ``unwrap.plots``:
figures render at display resolution (100 dpi) in the notebook cell and are
saved as 300 dpi vector files under ``<repo>/figures/beetles/``. Every public
figure function accepts a ``save`` flag (on by default) and an explicit
repo-relative ``save_path`` (the notebook always passes it); the written files
are gitignored.

Palette: light OFF is grey, light ON is gold (matching the paper figures).
"""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import arviz as az
from scipy.stats import circmean, circstd, vonmises
from matplotlib.lines import Line2D

from unwrap import plots as _plots
from unwrap.circular import sector_probability
from unwrap.circular import (
    A_of_kappa,
    circ_mod as _circ_mod,
    circ_xerr_from_interval as _circ_xerr,
    circular_mean as _circ_mean,
    linear_hdi as _linear_hdi,
    resultant_length_angles,
    von_mises_kde,
)

from unwrap.link.numpy import circular_modulo as _circular_modulo, softplus as _softplus

from .posthoc import (
    beetle_directions,
    between_agreement,
    population_agreement,
    population_directions,
    ppc_bootstrap_stats,
)

#: Publication figures for this study live in <repo>/figures/beetles/, anchored
#: on this file's location so the output does not depend on the kernel cwd
#: (the notebook may run from notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "beetles"

# Light OFF is grey, light ON is gold (matches the paper figures).
OFF = "#9e9e9e"
ON = "#f4a300"

# Shared by the Python/R notebooks and publication figure. The paper reports
# south-southwest, not a surveyed azimuth: 202.5 degrees is its nominal compass
# bearing. Do not substitute the paper's 210-degree mean *beetle* heading.
STUDY_PATH = Path(__file__).with_name("study.json")
STUDY = json.loads(STUDY_PATH.read_text(encoding="utf-8"))
FLOOD_DIR = np.deg2rad(STUDY["sector_center_degrees"])
FLOOD_HALFWIDTH = np.deg2rad(STUDY["sector_halfwidth_degrees"])

#: Study-specific rcParams on top of the house style (the house style already
#: sets Arial, the 100/300 dpi tiers, type-42 PDF outlines and hairline
#: axes/ticks).
_EXTRA_RC = {
    "svg.fonttype": "none",
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
}


def set_style():
    """Consistent figure style across the notebook (house style + the study's
    SVG/hairline additions; figures under ``FIG_DIR``)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/beetles/x.svg``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


# ---------------------------------------------------------------------------
# Small circular-statistics helpers (plotting-adjacent, kept here).
# ---------------------------------------------------------------------------
def circ_median(angles):
    """Circular median by the minimum cumulative angular difference."""
    angles = np.sort(angles)
    diffs = np.abs(np.angle(np.exp(1j * (angles[:, None] - angles[None, :]))))
    sum_diffs = np.sum(diffs, axis=1)
    return angles[np.argmin(sum_diffs)]


# Figure 1: ring plots of the raw bearings, one per beetle.
# ---------------------------------------------------------------------------
#: Ink and rule colours of the publication figure.
INK = "#262626"
MUTED = "#686868"
RULE = "#dededc"


def plot_data_polar(df, *, save=True,
                    save_path="figures/beetles/data_individual_polar_grid.pdf"):
    """One ring plot per beetle, in the style of panel b of the publication
    figure: bearings clockwise from north, viewed from above, the light-off
    exits as grey dots on the ring and the light-on exits as gold dots just
    outside it, and each condition's mean resultant vector (its length is the
    mean resultant length, 1 at the ring) as an arrow from the centre. The
    arc marks the floodlight sector."""
    individuals = sorted(df["Individual"].unique(), key=lambda v: int(v))
    n_cols = 5
    n_rows = int(np.ceil(len(individuals) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, subplot_kw={"projection": "polar"},
                             figsize=(7.2, 1.75 * n_rows + 0.45))
    theta = np.linspace(-np.pi, np.pi, 361)
    sector = np.linspace(FLOOD_DIR - FLOOD_HALFWIDTH, FLOOD_DIR + FLOOD_HALFWIDTH, 60)
    radii = {0: 1.0, 1: 1.2}
    for ax, individual in zip(axes.flat, individuals):
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_axis_off()
        for angle in np.arange(4) * np.pi / 2:
            ax.plot([angle, angle], [0, 1.0], lw=0.5, color=RULE, zorder=0)
        ax.plot(theta, np.ones_like(theta), lw=0.7, color="#c9c9c9", zorder=1)
        ax.plot(sector, np.full_like(sector, 1.42), color=INK, lw=0.8)
        for angle in (sector[0], sector[-1]):
            ax.plot([angle, angle], [1.38, 1.46], color=INK, lw=0.8)
        rows = df[df["Individual"] == individual]
        for light, color in ((0, OFF), (1, ON)):
            angles = rows.loc[rows["Light"] == light, "HeadingRadians"].dropna().to_numpy()
            if angles.size == 0:
                continue
            ax.scatter(angles, np.full_like(angles, radii[light]), s=11, color=color,
                       edgecolor="white", linewidth=0.35, zorder=4, clip_on=False)
            mean = _circ_mean(angles)
            length = resultant_length_angles(angles)
            ax.annotate("", xy=(mean, length), xytext=(mean, 0),
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=1.4,
                                        mutation_scale=7, shrinkA=0, shrinkB=0),
                        zorder=5)
        ax.set_ylim(0, 1.5)
        ax.set_title(f"Beetle {individual}", fontsize=8, color=INK, pad=2)
    for ax in list(axes.flat)[len(individuals):]:
        ax.set_visible(False)
    # Compass labels once, on the first ring.
    first = axes.flat[0]
    for angle, label in zip(np.arange(4) * np.pi / 2, ("N", "E", "S", "W")):
        first.text(angle, 1.62 if label == "S" else 1.34, label, ha="center", va="center",
                   color=MUTED, fontsize=7)
    handles = [
        Line2D([], [], color=OFF, marker="o", linestyle="none", ms=4.5, label="Light off"),
        Line2D([], [], color=ON, marker="o", linestyle="none", ms=4.5, label="Light on"),
        Line2D([], [], color=INK, lw=1.4, label="Mean resultant vector"),
        Line2D([], [], color=INK, lw=0.8, label=f"Floodlight sector (±{np.rad2deg(FLOOD_HALFWIDTH):.0f}°)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8,
               handlelength=1.4, columnspacing=1.6, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.93, bottom=0.12, wspace=0.35, hspace=0.45)
    _save(fig, save, save_path)
    return fig



# ---------------------------------------------------------------------------
# Figure 2 (panel b): polar KDE of the population-level mu posterior.
# ---------------------------------------------------------------------------
def plot_polar_mu_kde(idata_treat, df, circular_modulo, flood_dir=None,
                      flood_halfwidth=FLOOD_HALFWIDTH, theta_grid_n=361,
                      kappa_bw=80.0, *, save=True,
                      save_path="figures/beetles/treat_polar_mu_kde_clean.pdf"):
    """Polar kernel density of the population-level posterior of mu under each
    lighting condition (grey = off, gold = on), with the floodlight direction
    marked by an arc and each individual's condition mean as a dot on the outer
    ring."""
    _ensure_style()

    post = idata_treat.posterior
    mu_off, mu_on = (None if m is None else m.reshape(-1)
                     for m in population_directions(post))

    # With no light-off mean direction (the treatment model) only the
    # light-on population direction has a posterior to draw.
    theta = np.linspace(-np.pi, np.pi, theta_grid_n)
    kde_on = von_mises_kde(mu_on, theta, kappa_bw)
    kde_off = None if mu_off is None else von_mises_kde(mu_off, theta, kappa_bw)

    max_kde = kde_on.max() if kde_off is None else max(kde_off.max(), kde_on.max())
    ring_base, ring_amp = 0.5, 0.5
    r_on = ring_base + ring_amp * (kde_on / max_kde)
    r_off = None if kde_off is None else ring_base + ring_amp * (kde_off / max_kde)

    fig = plt.figure(figsize=(3.0, 3.0))
    ax = fig.add_subplot(111, projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)

    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.grid(False)
    ax.spines["polar"].set_visible(False)

    if r_off is not None:
        ax.fill_between(theta, ring_base, r_off, color=OFF, alpha=0.22, linewidth=0)
        ax.plot(theta, r_off, color=OFF, lw=2)
    ax.fill_between(theta, ring_base, r_on, color=ON, alpha=0.22, linewidth=0)
    ax.plot(theta, r_on, color=ON, lw=2)

    r_pts = ring_base + ring_amp * 1.22
    ax.plot(theta, np.full_like(theta, r_pts), color="0.75", lw=0.9, zorder=1)

    if flood_dir is not None:
        th = np.linspace(flood_dir - flood_halfwidth, flood_dir + flood_halfwidth, 200)
        r_on_max = float(np.max(r_on))
        r_mark = r_on_max + 0.4 * (r_pts - r_on_max)

        ax.plot(th, np.full_like(th, r_mark), color="black", lw=1.1, ls="-",
                alpha=0.75, zorder=6)

        cap = 0.03 * r_pts
        ax.plot([flood_dir, flood_dir], [r_mark - cap, r_mark + cap],
                color="black", lw=1.1, alpha=0.75, zorder=7)
        for t_end in (flood_dir - flood_halfwidth, flood_dir + flood_halfwidth):
            ax.plot([t_end, t_end], [r_mark - cap, r_mark + cap],
                    color="black", lw=1.1, alpha=0.75, zorder=7)

    for ind in df["Individual"].unique():
        sub = df[df["Individual"] == ind]
        off_heads = sub.loc[sub["Light"] == 0, "HeadingRadians"].dropna().to_numpy()
        on_heads = sub.loc[sub["Light"] == 1, "HeadingRadians"].dropna().to_numpy()

        if off_heads.size:
            ang = circular_modulo(circmean(off_heads, high=np.pi, low=-np.pi))
            ax.scatter([ang], [r_pts], s=100, color=OFF, edgecolor="none", alpha=0.95, zorder=3)
        if on_heads.size:
            ang = circular_modulo(circmean(on_heads, high=np.pi, low=-np.pi))
            ax.scatter([ang], [r_pts], s=100, color=ON, edgecolor="none", alpha=0.95, zorder=3)

    ax.set_rlim(0, r_pts * 1.1)

    fig.tight_layout(pad=0.2)
    _save(fig, save, save_path)
    return fig


def _ensure_style():
    plt.rcParams.update({
        "font.size": 11,
        "font.family": "Arial",
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.fonttype": "none",
    })


# ---------------------------------------------------------------------------
# Figure 3 (panels c-f): within/between concentration + floodlight attraction.
# ---------------------------------------------------------------------------


def _mean_hdi(samples, hdi_prob=0.89):
    s = np.asarray(samples).ravel()
    lo, hi = az.hdi(s, prob=hdi_prob)  # arviz 1.x: hdi_prob -> prob
    return float(s.mean()), float(lo), float(hi)


def _errorbar_mean_hdi(ax, y, samples, color, hdi_prob=0.89, capsize=3, lw=1, ms=6,
                       label=None):
    """Posterior mean and HDI as a horizontal error bar in row ``y``."""
    m, lo, hi = _mean_hdi(samples, hdi_prob=hdi_prob)
    # A mean can lie outside a shortest HDI (or a roundoff-width interval).
    # Draw the interval independently instead of inventing negative xerr.
    midpoint = (lo + hi) / 2
    # Above the spines and unclipped, so a cap at an axis limit stays visible.
    bars = ax.errorbar([midpoint], [y], xerr=[(hi - lo) / 2], fmt="none",
                       ecolor=color, elinewidth=lw, capsize=capsize, zorder=5)
    for artist in (*bars.lines[1], *bars.lines[2]):
        artist.set_clip_on(False)
    ax.plot([m], [y], "o", color=color, markersize=ms, label=label, zorder=6, clip_on=False)


def _vonmises_interval_mass(mu, kappa, a, b):
    """Von Mises mass on the arc from ``a`` to ``b`` (clockwise, radians).

    The arc is the sector centred halfway between ``a`` and ``b``, so this
    is :func:`unwrap.circular.sector_probability` (the shared helper).
    """
    half = ((b - a) % (2 * np.pi)) / 2
    return sector_probability(mu, kappa, half, center=a + half)


def typical_mass(mu, kappa, a, b):
    """Sector mass for a typical beetle (offsets at zero). ``mu=None`` is a
    population with no mean direction (circular uniform): averaged over it,
    the mass is the sector's share of the circle whatever ``kappa`` is."""
    if mu is None:
        return np.full(np.shape(kappa), ((b - a) % (2 * np.pi)) / (2 * np.pi))
    return _vonmises_interval_mass(mu, kappa, a, b)


def typical_density(x, mu, kappa):
    """Predictive density at ``x`` for a typical beetle; ``mu=None`` as in
    :func:`typical_mass` (the uniform density ``1 / (2 pi)``)."""
    if mu is None:
        return np.full(np.shape(kappa), 1 / (2 * np.pi))
    return vonmises.pdf(x, kappa, loc=mu)


def floodlight_estimands(post, circular_modulo, softplus, flood_dir=FLOOD_DIR,
                         halfwidth=FLOOD_HALFWIDTH):
    """Population- and individual-level floodlight summaries, per posterior draw.

    Population summaries use the fixed effects (individual offsets set to
    zero). Individual summaries use each beetle's fitted direction and
    concentration: the fixed effects plus that beetle's offsets on both
    ``mu`` (its offset in that condition) and ``kappa``. Returns arrays shaped (condition, draw) for the
    population and (condition, draw, beetle) for individuals.

    - ``mass``: predictive probability within +/-``halfwidth`` of ``flood_dir``.
    - ``density``: predictive density at ``flood_dir``, per radian
      (uniform = 1 / (2 pi)).
    """
    def fixed(name):
        return post[name].transpose("chain", "draw").values.reshape(-1)

    dim = [d for d in post["kappa_1|Individual"].dims if d not in ("chain", "draw")][0]

    def offsets(name):
        values = post[name].transpose("chain", "draw", dim).values
        return values.reshape(-1, values.shape[-1])

    mu = [None if m is None else m.reshape(-1) for m in population_directions(post)]
    kappa = np.stack([softplus(fixed("kappa_Intercept")),
                      softplus(fixed("kappa_Intercept") + fixed("kappa_Light"))])
    mu_ind = np.stack([d.reshape(-1, d.shape[-1]) for d in beetle_directions(post)])
    kappa_ind = np.stack([
        softplus(fixed("kappa_Intercept")[:, None] + offsets("kappa_1|Individual")),
        softplus((fixed("kappa_Intercept") + fixed("kappa_Light"))[:, None]
                 + offsets("kappa_1|Individual") + offsets("kappa_Light|Individual")),
    ])
    a, b = flood_dir - halfwidth, flood_dir + halfwidth
    return {
        "kappa": kappa,
        "kappa_individual": kappa_ind,
        "mass": np.stack([typical_mass(m, k, a, b) for m, k in zip(mu, kappa)]),
        "mass_individual": _vonmises_interval_mass(mu_ind, kappa_ind, a, b),
        "density": np.stack([typical_density(flood_dir, m, k) for m, k in zip(mu, kappa)]),
        "density_individual": vonmises.pdf(flood_dir, kappa_ind, loc=mu_ind),
    }


def level_summaries(post, flood_dir=FLOOD_DIR, halfwidth=FLOOD_HALFWIDTH):
    """The summaries of panels c-f at two levels, per posterior draw.

    For each key (``within``, ``between``, ``mass``, ``difference``,
    ``density``, ``density_difference``):

    - ``key``: the ten fitted beetles, (condition, draw), or (draw,) for a
      difference: the per-draw average over the beetles of each beetle's
      value (``between``: the resultant length of their directions). Defined
      in both conditions under every model.
    - ``key + "_individual"``: each beetle, (condition, draw, beetle).
    - ``key + "_population"``: a list (off, on) for the population, ``None``
      where the model has none: a typical beetle (offsets at zero) for
      within-individual concentration and sector probability, a new beetle's
      agreement with the population for ``between``. The treatment model has
      no light-off population direction (LOIO prefers it to pooling the
      light-off directions), so a typical beetle's light-off exits are
      uniform: sector probability 0.25, density 1/(2 pi), agreement 0.
    """
    est = floodlight_estimands(post, _circular_modulo, _softplus, flood_dir, halfwidth)
    out = {}

    def add(key, individual, population):
        out[key] = individual.mean(axis=-1)
        out[f"{key}_individual"] = individual
        out[f"{key}_population"] = list(population)
        diff = f"{key}_difference" if key != "mass" else "difference"
        out[diff] = out[key][1] - out[key][0]
        out[f"{diff}_individual"] = individual[1] - individual[0]
        pop = out[f"{key}_population"]
        out[f"{diff}_population"] = (None if any(p is None for p in pop)
                                    else pop[1] - pop[0])

    add("within", A_of_kappa(est["kappa_individual"]), list(A_of_kappa(est["kappa"])))
    out["between"] = between_agreement(post)
    out["between_population"] = population_agreement(post)
    add("mass", est["mass_individual"], list(est["mass"]))
    add("density", est["density_individual"], list(est["density"]))
    return out


def _individual_means(ax, y, draws, color, width=0.16, size=14):
    """Posterior means for each beetle, jittered at random (fixed seed) in a
    narrow strip at row ``y``; rank-ordered offsets would suggest a trend."""
    means = np.asarray(draws).mean(axis=0)
    rng = np.random.default_rng([20261219, int(round(10 * y))])
    spread = rng.uniform(-0.5, 0.5, len(means)) * width
    ax.scatter(means, y + spread, s=size, color=color, alpha=0.85,
               edgecolor="white", linewidth=0.4, zorder=4, clip_on=False)
    return means


#: Rows of the off/on panels, top to bottom, the offset of the strip of
#: individual means below each population estimate, and the shared y range.
ROWS = (0, 1)
INDIVIDUAL_OFFSET = 0.3
ROW_LIMITS = (1.55, -0.5)


def _rows(ax, labels, rows=ROWS):
    """Category rows on the y-axis (first on top)."""
    ax.set_yticks(rows, labels)
    ax.set_ylim(*ROW_LIMITS)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)  # category rows need no axis line


#: Offset of the open population estimate above each row's estimate for the
#: fitted beetles (rows run downward, so negative is up).
POPULATION_OFFSET = -0.3


def _population_point(ax, y, samples, color, hdi_prob):
    """A population estimate as an open point with its HDI."""
    mean, lo, hi = _mean_hdi(samples, hdi_prob)
    ax.plot([lo, hi], [y, y], color=color, lw=1, zorder=3)
    ax.scatter([mean], [y], s=30, facecolor="white", edgecolor=color, linewidth=1.1, zorder=4)


def _level_panel(ax, levels, key, hdi_prob, *, difference=False, individuals=True):
    """One summary panel: the population (filled, mean and HDI), each beetle
    (small points below), and for between-individual agreement the ten
    beetles together (open, below)."""
    pop = levels[f"{key}_population"]
    if key == "between":
        if any(p is None for p in pop):  # the additive model: the ten beetles only
            pop, sample = list(levels["between"]), None
        else:
            sample = levels["between"]
    else:
        sample = None
    if difference:
        series = [(sum(ROWS) / 2, pop, levels.get(f"{key}_individual"), None, ON)]
    else:
        series = [(row, pop[c],
                   levels[f"{key}_individual"][c] if f"{key}_individual" in levels else None,
                   None if sample is None else sample[c], color)
                  for c, (row, color) in enumerate(zip(ROWS, (OFF, ON)))]
    for row, draws, ind, together, color in series:
        if individuals and ind is not None:
            _individual_means(ax, row + INDIVIDUAL_OFFSET, ind, color)
        if together is not None:
            _population_point(ax, row + INDIVIDUAL_OFFSET, together, color, hdi_prob)
        _errorbar_mean_hdi(ax, row, draws, color, hdi_prob=hdi_prob, capsize=3)


def plot_concentration(idata_treat, df, circular_modulo, softplus,
                       flood_dir=FLOOD_DIR, hdi_prob=0.90, *,
                       show_individuals=True, save=True,
                       save_path="figures/beetles/treat_concentration_plus_floodlight.pdf"):
    """Four panels (:func:`level_summaries`): within-individual concentration
    (mean resultant length), between-individual agreement, the probability of
    an exit within +/-45 deg of the floodlight, and the on-minus-off change in
    that probability.

    Filled points and capped bars (posterior mean, 90% HDI) are the
    population: a typical beetle, or in the agreement panel a new beetle's
    agreement with the population direction. With the treatment model there
    is no light-off population direction (LOIO prefers it to a shared one),
    so a typical beetle's light-off exits are uniform: agreement 0,
    probability 0.25. With ``show_individuals`` each beetle's posterior mean
    sits in a strip below; open points there are the ten beetles' agreement
    with each other."""
    _ensure_style()
    levels = level_summaries(idata_treat.posterior, flood_dir)
    fig, axes = plt.subplots(1, 4, figsize=(10.0, 2.6))
    centre = sum(ROWS) / 2
    panels = (("Within-individual\nconcentration", "within", False, "Mean resultant length"),
              ("Between-individual\nagreement", "between", False, "Mean resultant length"),
              ("Floodlight\nattraction", "mass", False, "Exit probability (+-45 deg)"),
              ("Floodlight\ntreatment effect", "difference", True,
               "Change in exit\nprobability (+-45 deg)"))
    for ax, (title, key, difference, xlabel) in zip(axes, panels):
        ax.set_title(title)
        _level_panel(ax, levels, key, hdi_prob, difference=difference,
                     individuals=show_individuals)
        ax.set_xlabel(xlabel)
        ax.set_xlim(-0.03, 1.0)
        _rows(ax, ["On - Off"], rows=[centre]) if difference else _rows(ax, ["Off", "On"])
    uniform_mass = 2 * FLOOD_HALFWIDTH / (2 * np.pi)
    axes[2].axvline(uniform_mass, color="k", lw=1, ls=(0, (5, 5)), zorder=1)
    axes[2].text(uniform_mass + 0.02, ROW_LIMITS[1], "Uniform", ha="left", va="top", fontsize=10)
    floor = min(_mean_hdi(levels["difference_population"], hdi_prob)[1],
                levels["difference_individual"].mean(axis=0).min())
    if floor < -0.03:
        axes[3].set_xlim(floor - 0.025, 1.0)
        axes[3].axvline(0, color="k", lw=0.6, zorder=1)
    handles = [
        Line2D([], [], color="k", marker="o", ms=5, lw=1, label="Population (typical or new beetle)"),
        Line2D([], [], color="k", marker="o", ms=3, lw=0, alpha=0.85, label="Each beetle"),
        Line2D([], [], color="k", marker="o", ms=5, lw=1, markerfacecolor="white",
               label="The ten beetles together"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    _save(fig, save, save_path)
    return fig


def plot_floodlight_density(idata_treat, circular_modulo, softplus,
                            flood_dir=FLOOD_DIR, hdi_prob=0.90, *, save=True,
                            save_path="figures/beetles/floodlight_point_density.pdf"):
    """Supplement to the floodlight-attraction panels: predictive density at
    the lamp bearing itself instead of probability within the +/-45 sector.

    Left: density at ``flood_dir`` by condition. Right: the paired on-minus-off
    change. As :func:`plot_concentration`: filled points and bars are a
    typical beetle (posterior mean, 90% HDI; uniform with the light off under
    the treatment model) and small points are each beetle. Density
    is per radian, so the dashed line marks the uniform value 1/(2 pi).
    """
    _ensure_style()
    levels = level_summaries(idata_treat.posterior, flood_dir)
    uniform = 1 / (2 * np.pi)
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.4))
    centre = sum(ROWS) / 2
    top = max([levels["density_individual"].mean(axis=1).max()]
              + [_mean_hdi(p, hdi_prob)[2] for p in levels["density_population"] if p is not None])

    ax = axes[0]
    ax.set_title("Density at\nthe floodlight")
    _level_panel(ax, levels, "density", hdi_prob)
    ax.axvline(uniform, color="k", lw=1, ls=(0, (5, 5)), zorder=1)
    ax.text(uniform + 0.02 * top, ROW_LIMITS[1], "Uniform", ha="left", va="top", fontsize=10)
    _rows(ax, ["Off", "On"])
    ax.set_xlabel("Predictive density at lamp\nbearing (per radian)")
    ax.set_xlim(-0.03 * top, top * 1.05)

    ax = axes[1]
    ax.set_title("Floodlight\ntreatment effect")
    _level_panel(ax, levels, "density_difference", hdi_prob, difference=True)
    ind = levels["density_difference_individual"].mean(axis=0)
    _, lo, hi = _mean_hdi(levels["density_difference_population"], hdi_prob)
    ax.axvline(0, color="k", lw=0.6, zorder=1)
    _rows(ax, ["On - Off"], rows=[centre])
    ax.set_xlabel("Difference in predictive\ndensity (per radian)")
    ax.set_xlim(min(0.0, lo, ind.min()) * 1.1, max(hi, ind.max()) * 1.05)

    fig.tight_layout()
    _save(fig, save, save_path)
    return fig


#: Interval level for the supplemental PPC figure. The paper reports every
#: interval at 90%.
PPC_HDI_PROB = 0.90
#: Text sizes for the supplemental PPC figure.
PPC_RC = {"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
          "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8}


# ---------------------------------------------------------------------------
# Figure 4: supplemental PPC — bootstrap (data) vs posterior (model).
# ---------------------------------------------------------------------------
def _to_360(rad):
    return (np.degrees(rad) + 360) % 360


def _circ_hdi_centered(samples, prob=PPC_HDI_PROB):
    a = np.asarray(samples, float)
    if a.size == 0:
        return np.nan, np.nan, np.nan
    m = _circ_mean(a)
    d = _circ_mod(a - m)
    lo_d, hi_d = _linear_hdi(d, prob)
    lo = float(_circ_mod(m + lo_d))
    hi = float(_circ_mod(m + hi_d))
    return m, lo, hi


def _restore_ticks(ax):
    _plots.tick_style(ax, width=0.6, length=3)


def plot_ppc(idata_treat, model_treat, df, *, save=True,
             save_path="figures/beetles/beetle_posterior_predictive_check.pdf"):
    """Supplemental PPC figure comparing a nonparametric bootstrap of the data
    against the model posterior: group mean direction (a) and group alignment
    (b) by condition on top, per-individual mean direction (c = OFF, d = ON)
    and per-individual concentration (e = OFF, f = ON) below; each point
    shows the bootstrap (open marker) vs the posterior (filled), light OFF in
    grey and ON in gold.

    The post-hoc statistics are computed here (the bootstrap resampling, the
    per-draw per-group posterior directions and concentrations, and the
    log-likelihood cross-check of the PyMC-graph response parameters, via
    ``posthoc.ppc_bootstrap_stats``); the notebook cell is a single
    call.
    """
    ppc = ppc_bootstrap_stats(idata_treat, model_treat, df)
    (
        bootG,
        boot_mu_off,
        boot_mu_on,
        boot_R_off,
        boot_R_on,
        indivs,
        mu_pop_off_draw,
        mu_pop_on_draw,
        mu_off_draw,
        mu_on_draw,
        R_off_draw,
        R_on_draw,
        R_group_off_draw,
        R_group_on_draw,
    ) = (
        ppc["bootG"],
        ppc["boot_mu_off"],
        ppc["boot_mu_on"],
        ppc["boot_R_off"],
        ppc["boot_R_on"],
        ppc["indivs"],
        ppc["mu_pop_off_draw"],
        ppc["mu_pop_on_draw"],
        ppc["mu_off_draw"],
        ppc["mu_on_draw"],
        ppc["R_off_draw"],
        ppc["R_on_draw"],
        ppc["R_group_off_draw"],
        ppc["R_group_on_draw"],
    )
    _ensure_style()
    nT = len(indivs)

    # ---- group-level summaries (90% HDIs) ----
    muG_off_m_b, muG_off_lo_b, muG_off_hi_b = _circ_hdi_centered(bootG["mu_off"][~np.isnan(bootG["mu_off"])])
    muG_on_m_b, muG_on_lo_b, muG_on_hi_b = _circ_hdi_centered(bootG["mu_on"][~np.isnan(bootG["mu_on"])])
    muG_off_m_p, muG_off_lo_p, muG_off_hi_p = _circ_hdi_centered(mu_pop_off_draw)
    muG_on_m_p, muG_on_lo_p, muG_on_hi_p = _circ_hdi_centered(mu_pop_on_draw)

    R_off_b = bootG["R_off"][~np.isnan(bootG["R_off"])]
    R_on_b = bootG["R_on"][~np.isnan(bootG["R_on"])]
    R_off_m_b, (R_off_lo_b, R_off_hi_b) = np.nanmean(R_off_b), _linear_hdi(R_off_b, PPC_HDI_PROB)
    R_on_m_b, (R_on_lo_b, R_on_hi_b) = np.nanmean(R_on_b), _linear_hdi(R_on_b, PPC_HDI_PROB)
    R_off_m_p, (R_off_lo_p, R_off_hi_p) = np.mean(R_group_off_draw), _linear_hdi(R_group_off_draw, PPC_HDI_PROB)
    R_on_m_p, (R_on_lo_p, R_on_hi_p) = np.mean(R_group_on_draw), _linear_hdi(R_group_on_draw, PPC_HDI_PROB)

    # ---- per-individual rows ----
    indiv_mu_rows, indiv_R_rows = [], []
    for j, t in enumerate(indivs):
        for cond, b_mu, b_r, p_mu, p_r in [("OFF", boot_mu_off, boot_R_off,
                                            mu_off_draw, R_off_draw),
                                           ("ON", boot_mu_on, boot_R_on,
                                            mu_on_draw, R_on_draw)]:
            if b_mu[t].size:
                m, lo, hi = _circ_hdi_centered(b_mu[t])
                indiv_mu_rows.append((cond, t, m, lo, hi, "bootstrap"))
                indiv_R_rows.append((cond, t, float(np.mean(b_r[t])),
                                     *_linear_hdi(b_r[t], PPC_HDI_PROB), "bootstrap"))
            m, lo, hi = _circ_hdi_centered(p_mu[:, j])
            indiv_mu_rows.append((cond, t, m, lo, hi, "posterior"))
            indiv_R_rows.append((cond, t, float(np.mean(p_r[:, j])),
                                 *_linear_hdi(p_r[:, j], PPC_HDI_PROB), "posterior"))

    mu_tbl = pd.DataFrame(indiv_mu_rows, columns=["Condition", "Individual", "mean", "low", "high", "Source"])
    R_tbl = pd.DataFrame(indiv_R_rows, columns=["Condition", "Individual", "mean", "low", "high", "Source"])

    # ---- figure layout ----
    OFF_COLOR, ON_COLOR = OFF, ON
    OFF_MARK, ON_MARK = "s", "o"
    # Supplement-sized text, matching the published figure; restored on exit.
    _rc_saved = {k: plt.rcParams[k] for k in PPC_RC}
    plt.rcParams.update(PPC_RC)
    fig = plt.figure(figsize=(8.8, max(3.4, 0.28 * nT + 2.2)))
    gs = fig.add_gridspec(2, 4, height_ratios=[0.55, max(1.2, 0.55 + 0.05 * nT)],
                          wspace=0.45, hspace=0.38)

    ax_g_mu, ax_g_R = fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4])
    ax_mu_off, ax_mu_on = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    ax_R_off, ax_R_on = fig.add_subplot(gs[1, 2]), fig.add_subplot(gs[1, 3])

    PANEL_FS = 10

    def _panel_label(ax, lab):
        ax.text(0.05, 1.0, lab, transform=ax.transAxes, ha="left", va="top",
                fontsize=PANEL_FS, fontweight="bold", fontfamily="Arial",
                clip_on=False, zorder=10)

    _panel_label(ax_g_mu, "a.")
    _panel_label(ax_g_R, "b.")
    _panel_label(ax_mu_off, "c.")
    _panel_label(ax_mu_on, "d.")
    _panel_label(ax_R_off, "e.")
    _panel_label(ax_R_on, "f.")

    # (A) group mean direction
    y_base = np.array([0.0, 1.0])
    y_boot, y_post = y_base - 0.12, y_base + 0.12

    def _plot_dir_point(ax, m, lo, hi, y, color, marker, filled):
        m_deg = _to_360(m)
        wlo, whi = _circ_xerr(m, lo, hi)
        ax.errorbar(m_deg, y, xerr=np.array([[wlo], [whi]]), fmt=marker, color=color,
                    ecolor=color, capsize=2, ms=3.2, mfc=(color if filled else "white"),
                    mec=color, mew=0.9, lw=(1.2 if filled else 1.0), zorder=3)

    _plot_dir_point(ax_g_mu, muG_off_m_b, muG_off_lo_b, muG_off_hi_b, y_boot[0], OFF_COLOR, OFF_MARK, filled=False)
    _plot_dir_point(ax_g_mu, muG_off_m_p, muG_off_lo_p, muG_off_hi_p, y_post[0], OFF_COLOR, OFF_MARK, filled=True)
    _plot_dir_point(ax_g_mu, muG_on_m_b, muG_on_lo_b, muG_on_hi_b, y_boot[1], ON_COLOR, ON_MARK, filled=False)
    _plot_dir_point(ax_g_mu, muG_on_m_p, muG_on_lo_p, muG_on_hi_p, y_post[1], ON_COLOR, ON_MARK, filled=True)

    ax_g_mu.set_yticks(y_base); ax_g_mu.set_yticklabels(["Off", "On"])
    ax_g_mu.set_xlim(0, 360); ax_g_mu.set_xticks([0, 90, 180, 270, 360])
    ax_g_mu.set_xlabel("Mean direction (deg)"); ax_g_mu.set_title("Population-level mean direction")
    _restore_ticks(ax_g_mu)

    # (B) group alignment
    rows = [("OFF", OFF_COLOR, OFF_MARK, R_off_m_b, R_off_lo_b, R_off_hi_b, R_off_m_p, R_off_lo_p, R_off_hi_p),
            ("ON", ON_COLOR, ON_MARK, R_on_m_b, R_on_lo_b, R_on_hi_b, R_on_m_p, R_on_lo_p, R_on_hi_p)]
    for i, (_, col, mark, mb, lob, hib, mp, lop, hip) in enumerate(rows):
        if np.isfinite(mb):
            ax_g_R.errorbar(mb, y_boot[i], xerr=np.array([[mb - lob], [hib - mb]]), fmt=mark,
                            color=col, ecolor=col, capsize=2, ms=3.2, mfc="white", mec=col,
                            mew=0.9, lw=1.0, zorder=3)
        if np.isfinite(mp):
            ax_g_R.errorbar(mp, y_post[i], xerr=np.array([[mp - lop], [hip - mp]]), fmt=mark,
                            color=col, ecolor=col, capsize=2, ms=3.2, mfc=col, mec=col,
                            mew=0.9, lw=1.2, zorder=3)
    ax_g_R.set_yticks(y_base); ax_g_R.set_yticklabels(["Off", "On"])
    ax_g_R.set_xlim(0, 1.0); ax_g_R.set_xlabel("Mean resultant length"); ax_g_R.set_title("Between-individual concentration")
    _restore_ticks(ax_g_R)

    # individuals (bottom)
    def _plot_ind_mu(ax, cond, col, mark):
        sub = mu_tbl[mu_tbl["Condition"] == cond]
        for j, t in enumerate(indivs):
            for src, dy, fill in [("bootstrap", -0.14, "white"), ("posterior", 0.14, col)]:
                r = sub[(sub["Individual"] == t) & (sub["Source"] == src)]
                if not r.empty:
                    m = r["mean"].iloc[0]
                    wlo, whi = _circ_xerr(m, r["low"].iloc[0], r["high"].iloc[0])
                    ax.errorbar(_to_360(m), j + dy, xerr=np.array([[wlo], [whi]]), fmt=mark,
                                color=col, ecolor=col, capsize=2, ms=2.7, mfc=fill, mec=col,
                                mew=0.8, lw=0.9, zorder=3)

    def _plot_ind_R(ax, cond, col, mark):
        sub = R_tbl[R_tbl["Condition"] == cond]
        for j, t in enumerate(indivs):
            for src, dy, fill in [("bootstrap", -0.14, "white"), ("posterior", 0.14, col)]:
                r = sub[(sub["Individual"] == t) & (sub["Source"] == src)]
                if not r.empty:
                    m = r["mean"].iloc[0]
                    ax.errorbar(m, j + dy, xerr=np.array([[m - r["low"].iloc[0]],
                                                         [r["high"].iloc[0] - m]]),
                                fmt=mark, color=col, ecolor=col, capsize=2, ms=2.7,
                                mfc=fill, mec=col, mew=0.8, lw=0.9, zorder=3)

    _plot_ind_mu(ax_mu_off, "OFF", OFF_COLOR, OFF_MARK)
    _plot_ind_mu(ax_mu_on, "ON", ON_COLOR, ON_MARK)
    _plot_ind_R(ax_R_off, "OFF", OFF_COLOR, OFF_MARK)
    _plot_ind_R(ax_R_on, "ON", ON_COLOR, ON_MARK)

    for ax in (ax_mu_off, ax_mu_on, ax_R_off, ax_R_on):
        ax.set_yticks(np.arange(nT))
        ax.invert_yaxis()
        _restore_ticks(ax)
        for y in np.arange(-0.5, nT, 1.0):
            ax.axhline(y, color="0.90", lw=0.5, zorder=0)

    ax_mu_off.set_yticklabels(indivs)
    for ax in (ax_mu_on, ax_R_off, ax_R_on):
        ax.set_yticklabels([])
    ax_mu_off.set_xlim(0, 360); ax_mu_on.set_xlim(0, 360)
    ax_mu_off.set_xticks([0, 180, 360]); ax_mu_on.set_xticks([0, 180, 360])

    pL, pR = ax_mu_off.get_position(), ax_mu_on.get_position()
    fig.text(0.5 * (pL.x0 + pR.x1), pL.y0 - 0.04, "Individual mean direction (deg)",
             ha="center", va="top")
    pL, pR = ax_R_off.get_position(), ax_R_on.get_position()
    fig.text(0.5 * (pL.x0 + pR.x1), pL.y0 - 0.04, "Individual concentration (mean resultant length)",
             ha="center", va="top")

    handles = [Line2D([0], [0], marker="o", linestyle="none", mfc="white", mec="k", label="Bootstrap (data)"),
               Line2D([0], [0], marker="o", linestyle="none", mfc="k", mec="k", label="Posterior (model)"),
               Line2D([0], [0], color=OFF_COLOR, marker=OFF_MARK, label="Light Off"),
               Line2D([0], [0], color=ON_COLOR, marker=ON_MARK, label="Light On")]
    fig.legend(handles=handles, loc="upper center", ncol=4,
               bbox_to_anchor=(0.5, pL.y0 - 0.09))

    _save(fig, save, save_path)
    plt.rcParams.update(_rc_saved)
    return fig


# ---------------------------------------------------------------------------
# Leave-one-beetle-out comparison of the light model with the baseline.
# ---------------------------------------------------------------------------
def plot_loio_comparison(table, results, *, save=True,
                         save_path="figures/beetles/loio_elpd.pdf"):
    """(a) LOIO ELPD of each model, drawn as panel g of the publication
    figure (each model's ELPD ± 1 SE, or the paired differences from the
    best model where those intervals overlap); (b) each beetle's ELPD
    difference, treatment minus no treatment. ``table`` and ``results`` are
    ``posthoc.loio_comparison``'s outputs (treatment model first in
    ``results``, the baseline last; an additive-offsets entry between them
    is not drawn); ``table`` is kept for the call signature."""
    from . import figures

    names = list(results)
    light, base = results[names[0]], results[names[-1]]
    summary = figures.loio_summary_from_results(results)
    fig = plt.figure(figsize=(6.4, 1.9))
    figures.draw_loio(fig, (0.2, 0.24, 0.24, 0.56), summary)
    b = fig.add_axes((0.62, 0.24, 0.36, 0.56))
    beetle = np.array([int(g) for g in light.groups])
    order = np.argsort(beetle)
    beetle, diff = beetle[order], (light.elpd_i - base.elpd_i)[order]
    colors = [ON if d > 0 else OFF for d in diff]
    b.axhline(0.0, color=MUTED, lw=0.7, zorder=1)
    b.vlines(beetle, 0, diff, color=colors, linewidth=1.5, zorder=2)
    b.scatter(beetle, diff, color=colors, s=26, zorder=3, edgecolor="white", linewidth=0.45)
    b.set_xticks(beetle)
    b.set_xlim(beetle.min() - 0.6, beetle.max() + 0.6)
    b.set_xlabel("Beetle", fontsize=8, color=INK)
    b.set_ylabel("ELPD difference\n(treatment − no treatment)", fontsize=8, color=INK)
    b.tick_params(length=3, width=0.7, direction="out", labelsize=8, colors=INK)
    b.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace("-", "−")))
    b.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        b.spines[spine].set_linewidth(0.7)
        b.spines[spine].set_color(INK)
    b.grid(False)
    for x, letter, title in ((0.015, "a", "Model comparison"), (0.53, "b", "Per-beetle difference")):
        figures.panel_heading(fig, x, 0.95, letter, title, x + 0.035, align="left")
    _save(fig, save, save_path)
    return fig
