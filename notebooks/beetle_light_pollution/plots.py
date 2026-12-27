"""Figure helpers for the beetle light-pollution notebook.

The notebook keeps the statistical work (loading the data, fitting the von Mises
GLM with ``bambi``/``unwrap``, and the post-hoc computations in
``posthoc``). This module holds the matplotlib "how": the palette,
polar grids, KDE rings, error bars, layout, and the export of the figures.
``plot_ppc`` additionally calculates its statistics (``posthoc.ppc_stats``), so
its cell is a single call.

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
from scipy.stats import vonmises
from matplotlib.lines import Line2D

from unwrap import plots
from unwrap.circular import circular_mean, resultant_length
from unwrap.intervals import linear_hdi_mean
from unwrap.vonmises import sector_probability, resultant_length_from_concentration

from unwrap.link.numpy import softplus

from .posthoc import (
    individual_directions,
    new_individual_density,
    between_agreement,
    population_agreement,
    population_directions,
    ppc_stats,
)

#: Publication figures for this study live in <repo>/figures/beetles/, anchored
#: on this file's location so the output does not depend on the kernel cwd
#: (the notebook may run from notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "beetles"

# Light OFF is grey, light ON is gold (matches the paper figures).
OFF = "#9e9e9e"
ON = "#f4a300"
#: Differences, between the conditions or between two models: neither light off nor on.
DIFFERENCE = "#2f64ad"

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
EXTRA_RC = {
    "svg.fonttype": "none",
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
}


set_style, _save = plots.study_style(FIG_DIR, EXTRA_RC)


# ---------------------------------------------------------------------------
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
            mean = circular_mean(angles)
            length = resultant_length(angles)
            ax.annotate("", xy=(mean, length), xytext=(mean, 0),
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=1.4,
                                        mutation_scale=7, shrinkA=0, shrinkB=0),
                        zorder=5)
        ax.set_ylim(0, 1.5)
        ax.set_title(f"Individual {individual}", fontsize=8, color=INK, pad=2)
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



#: Density drawn at the outer rim of :func:`plot_new_individual`, the same for every
#: model so that their figures can be compared.
NEW_INDIVIDUAL_RIM = 1.15


def plot_new_individual(idata, df, *, title=None, save=True, save_path=None):
    """The population-level posterior predictive density of the bearings, with
    the light off (left) and on (right), for any of the four models.

    The curve is drawn outward from the inner ring (posterior mean and
    pointwise 90% HDI). The dashed ring is the density of uniform directions,
    1/(2 pi). Open circles on the outer ring are the observed mean directions
    of the beetles, and the arc marks the sector around the floodlight."""
    grid = np.linspace(-np.pi, np.pi, 360, endpoint=False)
    density = new_individual_density(idata.posterior, grid)
    base, ring = 0.40, 1.0
    scale = (ring - base) / NEW_INDIVIDUAL_RIM
    fig, axes = plt.subplots(1, 2, subplot_kw={"projection": "polar"}, figsize=(5.6, 2.95))
    circle = np.linspace(-np.pi, np.pi, 361)
    sector = np.linspace(FLOOD_DIR - FLOOD_HALFWIDTH, FLOOD_DIR + FLOOD_HALFWIDTH, 60)
    for light, (ax, color, name) in enumerate(zip(axes, (OFF, ON), ("Light off", "Light on"))):
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_axis_off()
        ax.plot(circle, np.full_like(circle, ring), lw=0.7, color="#c9c9c9", zorder=1)
        ax.plot(circle, np.full_like(circle, base + scale / (2 * np.pi)), lw=0.7, ls=(0, (4, 3)),
                color=MUTED, zorder=1)
        low, high = np.array([linear_hdi_mean(d, hdi_prob=0.90)[1:] for d in density[light].T]).T
        plots.ring_density(ax, grid, density[light].mean(axis=0), low, high, color=color,
                           base=base, scale=scale, alpha=0.3, lw=1.7)
        means = [circular_mean(g.to_numpy()) for _, g in
                 df[df["Light"] == light].groupby("Individual", observed=True)["HeadingRadians"]]
        ax.scatter(means, np.full(len(means), ring), s=26, facecolor="white", edgecolor=color,
                   linewidth=1.3, zorder=5, clip_on=False)
        ax.plot(sector, np.full_like(sector, 1.15), color=INK, lw=0.9)
        for angle in (sector[0], sector[-1]):
            ax.plot([angle, angle], [1.11, 1.19], color=INK, lw=0.9)
        for angle, label in zip(np.arange(4) * np.pi / 2, ("N", "E", "S", "W")):
            ax.text(angle, 1.31 if label == "S" else 1.14, label, ha="center", va="center",
                    color=MUTED, fontsize=7.5)
        ax.set_ylim(0, 1.3)
        ax.set_title(name, fontsize=9, color=INK, pad=7)
    fig.legend(handles=[
        Line2D([], [], color=INK, lw=1.7, label="Model"),
        Line2D([], [], color=INK, marker="o", mfc="white", mew=1.3, ls="none", ms=5,
               label="Data"),
        Line2D([], [], color=MUTED, lw=0.7, ls=(0, (4, 3)), label="Uniform"),
        Line2D([], [], color=INK, lw=0.9, label="Floodlight ±45°"),
    ], loc="lower center", ncol=2, frameon=False, fontsize=8, handlelength=1.8,
        columnspacing=1.8, bbox_to_anchor=(0.5, 0.0))
    if title:
        fig.suptitle(title, fontsize=9, color=INK, y=0.99)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.84, bottom=0.2, wspace=0.12)
    if save_path is not None:
        _save(fig, save, save_path)
    return fig


def ensure_style():
    """Set the font size, font and spines of the figures of this module, for a
    notebook that has not called ``set_style``."""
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


def typical_mass(mu, kappa, center, half_width):
    """Sector mass for a typical beetle (offsets at zero). ``mu=None`` is a
    population with no mean direction (circular uniform): averaged over it,
    the mass is the sector's share of the circle whatever ``kappa`` is."""
    if mu is None:
        return np.full(np.shape(kappa), half_width / np.pi)
    return sector_probability(mu, kappa, half_width, center)


def typical_density(x, mu, kappa):
    """Predictive density at ``x`` for a typical beetle; ``mu=None`` as in
    :func:`typical_mass` (the uniform density ``1 / (2 pi)``)."""
    if mu is None:
        return np.full(np.shape(kappa), 1 / (2 * np.pi))
    return vonmises.pdf(x, kappa, loc=mu)


def floodlight_estimands(post, flood_dir=FLOOD_DIR,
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
    mu_ind = np.stack([d.reshape(-1, d.shape[-1]) for d in individual_directions(post)])
    kappa_ind = np.stack([
        softplus(fixed("kappa_Intercept")[:, None] + offsets("kappa_1|Individual")),
        softplus((fixed("kappa_Intercept") + fixed("kappa_Light"))[:, None]
                 + offsets("kappa_1|Individual") + offsets("kappa_Light|Individual")),
    ])
    return {
        "kappa": kappa,
        "kappa_individual": kappa_ind,
        "mass": np.stack([typical_mass(m, k, flood_dir, halfwidth) for m, k in zip(mu, kappa)]),
        "mass_individual": sector_probability(mu_ind, kappa_ind, halfwidth, flood_dir),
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
      within-individual concentration and sector probability, the directions of
      beetles around the population direction for ``between``. The treatment model has
      no light-off population direction (LOIO prefers it to pooling the
      light-off directions), so a typical beetle's light-off exits are
      uniform: sector probability 0.25, density 1/(2 pi), mean resultant length 0.
    """
    est = floodlight_estimands(post, flood_dir, halfwidth)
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

    add("within", resultant_length_from_concentration(est["kappa_individual"]),
        list(resultant_length_from_concentration(est["kappa"])))
    out["between"] = between_agreement(post)
    out["between_population"] = population_agreement(post)
    add("mass", est["mass_individual"], list(est["mass"]))
    add("density", est["density_individual"], list(est["density"]))
    return out


def draw_mean_hdi(ax, y, samples, color, hdi_prob):
    """Posterior mean and HDI in row ``y``, above the spines and unclipped, so
    that a cap at an axis limit stays visible."""
    plots.plot_interval(ax, y, *linear_hdi_mean(samples, hdi_prob=hdi_prob), color=color,
                        ms=6, capsize=3, zorder=5, clip_on=False)


def draw_individual_means(ax, y, draws, color, width=0.16, size=14):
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


def category_rows(ax, labels, rows=ROWS):
    """Label the y-axis with one category per row, the first on top."""
    ax.set_yticks(rows, labels)
    ax.set_ylim(*ROW_LIMITS)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)  # category rows need no axis line


#: Offset of the open population estimate above each row's estimate for the
#: fitted beetles (rows run downward, so negative is up).
POPULATION_OFFSET = -0.3


def draw_population_point(ax, y, samples, color, hdi_prob):
    """A population estimate as an open point with its HDI."""
    mean, lo, hi = linear_hdi_mean(samples, hdi_prob)
    ax.plot([lo, hi], [y, y], color=color, lw=1, zorder=3)
    ax.scatter([mean], [y], s=30, facecolor="white", edgecolor=color, linewidth=1.1, zorder=4)


def draw_level_panel(ax, levels, key, hdi_prob, *, difference=False, individuals=True):
    """One summary panel: the population (filled, mean and HDI), each beetle
    (small points below), and for the between-individual concentration the ten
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
        series = [(sum(ROWS) / 2, pop, levels.get(f"{key}_individual"), None, DIFFERENCE)]
    else:
        series = [(row, pop[c],
                   levels[f"{key}_individual"][c] if f"{key}_individual" in levels else None,
                   None if sample is None else sample[c], color)
                  for c, (row, color) in enumerate(zip(ROWS, (OFF, ON)))]
    for row, draws, ind, together, color in series:
        if individuals and ind is not None:
            draw_individual_means(ax, row + INDIVIDUAL_OFFSET, ind, color)
        if together is not None:
            draw_population_point(ax, row + INDIVIDUAL_OFFSET, together, color, hdi_prob)
        draw_mean_hdi(ax, row, draws, color, hdi_prob)


def plot_concentration(idata_treat, df,
                       flood_dir=FLOOD_DIR, hdi_prob=0.90, *,
                       show_individuals=True, save=True,
                       save_path="figures/beetles/treat_concentration_plus_floodlight.pdf"):
    """Four panels (:func:`level_summaries`): the within- and between-individual
    concentrations (as mean resultant lengths), the probability of
    an exit within +/-45 deg of the floodlight, and the on-minus-off change in
    that probability.

    Filled points and capped bars (posterior mean, 90% HDI) are the
    population: a typical beetle, or for the between-individual concentration the
    directions of beetles around the population direction. With the treatment model there
    is no light-off population direction (LOIO prefers it to a shared one),
    so a typical beetle's light-off exits are uniform: mean resultant length 0,
    probability 0.25. With ``show_individuals`` each beetle's posterior mean
    sits in a strip below; open points there are the mean resultant length of
    the ten beetles' directions."""
    ensure_style()
    levels = level_summaries(idata_treat.posterior, flood_dir)
    fig, axes = plt.subplots(1, 4, figsize=(10.0, 2.6))
    centre = sum(ROWS) / 2
    panels = (("Within-individual\nconcentration", "within", False, "Mean resultant length"),
              ("Between-individual\nconcentration", "between", False, "Mean resultant length"),
              ("Floodlight\nattraction", "mass", False, "Exit probability (+-45 deg)"),
              ("Floodlight\ntreatment effect", "difference", True,
               "Change in exit\nprobability (+-45 deg)"))
    for ax, (title, key, difference, xlabel) in zip(axes, panels):
        ax.set_title(title)
        draw_level_panel(ax, levels, key, hdi_prob, difference=difference,
                         individuals=show_individuals)
        ax.set_xlabel(xlabel)
        ax.set_xlim(-0.03, 1.0)
        category_rows(ax, ["On - Off"], rows=[centre]) if difference else category_rows(ax, ["Off", "On"])
    uniform_mass = 2 * FLOOD_HALFWIDTH / (2 * np.pi)
    axes[2].axvline(uniform_mass, color="k", lw=1, ls=(0, (5, 5)), zorder=1)
    axes[2].text(uniform_mass + 0.02, ROW_LIMITS[1], "Uniform", ha="left", va="top", fontsize=10)
    floor = min(linear_hdi_mean(levels["difference_population"], hdi_prob)[1],
                levels["difference_individual"].mean(axis=0).min())
    if floor < -0.03:
        axes[3].set_xlim(floor - 0.025, 1.0)
        axes[3].axvline(0, color="k", lw=0.6, zorder=1)
    handles = [
        Line2D([], [], color="k", marker="o", ms=5, lw=1, label="Population"),
        Line2D([], [], color="k", marker="o", ms=3, lw=0, alpha=0.85, label="Individuals"),
        Line2D([], [], color="k", marker="o", ms=5, lw=1, markerfacecolor="white",
               label="Ten individuals together"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    _save(fig, save, save_path)
    return fig


def plot_floodlight_density(idata_treat,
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
    ensure_style()
    levels = level_summaries(idata_treat.posterior, flood_dir)
    uniform = 1 / (2 * np.pi)
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.4))
    centre = sum(ROWS) / 2
    top = max([levels["density_individual"].mean(axis=1).max()]
              + [linear_hdi_mean(p, hdi_prob)[2] for p in levels["density_population"] if p is not None])

    ax = axes[0]
    ax.set_title("Density at\nthe floodlight")
    draw_level_panel(ax, levels, "density", hdi_prob)
    ax.axvline(uniform, color="k", lw=1, ls=(0, (5, 5)), zorder=1)
    ax.text(uniform + 0.02 * top, ROW_LIMITS[1], "Uniform", ha="left", va="top", fontsize=10)
    category_rows(ax, ["Off", "On"])
    ax.set_xlabel("Predictive density at lamp\nbearing (rad$^{-1}$)")
    ax.set_xlim(-0.03 * top, top * 1.05)

    ax = axes[1]
    ax.set_title("Floodlight\ntreatment effect")
    draw_level_panel(ax, levels, "density_difference", hdi_prob, difference=True)
    ind = levels["density_difference_individual"].mean(axis=0)
    _, lo, hi = linear_hdi_mean(levels["density_difference_population"], hdi_prob)
    ax.axvline(0, color="k", lw=0.6, zorder=1)
    category_rows(ax, ["On - Off"], rows=[centre])
    ax.set_xlabel("Difference in predictive\ndensity (rad$^{-1}$)")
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
# Figure 4: posterior predictive check, between and within individuals.
# ---------------------------------------------------------------------------
def restore_ticks(ax):
    """Draw 0.6 pt, 3 pt long tick marks, which seaborn styles remove."""
    plots.tick_style(ax, width=0.6, length=3)


def draw_ppc_row(ax, row, y, quantity, *, offset=0.14, ms=3.0):
    """One condition of ``posthoc.ppc_stats``: the observed value (open marker)
    above the mean and HDI of the simulated data (filled marker), for the mean
    direction (``"mu"``, in degrees from 0 to 360) or the mean resultant length (``"R"``)."""
    color, marker = {"off": (OFF, "s"), "on": (ON, "o")}[row.condition]
    observed, mean, low, high = (getattr(row, f"{quantity}_{part}")
                                 for part in ("observed", "mean", "low", "high"))
    if quantity == "mu":
        below, above = np.degrees([mean - low, high - mean])
        observed, mean = np.degrees([observed, mean]) % 360
        low, high = mean - below, mean + above
    # An interval that crosses north continues at the other end of the axis.
    turns = [turn for turn in (-360, 0, 360) if low + turn < 360 and high + turn > 0]
    for turn in turns if quantity == "mu" else [0]:
        plots.plot_interval(ax, y + offset, mean + turn, low + turn, high + turn, color=color,
                            marker=marker, capsize=2, capthick=0.8, ms=ms, mew=0.8, lw=1.0)
    ax.plot(observed, y - offset, marker, mfc="white", mec=color, ms=ms, mew=0.8, zorder=5,
            clip_on=False)


def plot_ppc(idata_treat, model_treat, df, *, save=True,
             save_path="figures/beetles/beetle_posterior_predictive_check.pdf"):
    """Posterior predictive check of the light model at its two levels.

    Open markers are the observed values and filled markers the mean and 90% HDI
    of data simulated from the model (``posthoc.ppc_stats``), light off in grey and
    light on in amber.

    * a, b: the mean direction and the mean resultant length of the beetles' mean
      directions, against beetles drawn from the population. The model has no population direction with
      the light off, so a shows the light on only;
    * c, d: the mean direction of each beetle, against simulated headings of that beetle;
    * e, f: its mean resultant length, in the same way.
    """
    between, within = ppc_stats(idata_treat, model_treat, df, hdi_prob=PPC_HDI_PROB)
    ensure_style()
    with plt.rc_context(PPC_RC):
        fig = draw_ppc_panels(between, within)
        _save(fig, save, save_path)
    return fig


def draw_ppc_panels(between, within):
    """Draw the six panels of :func:`plot_ppc` from the two tables of
    ``posthoc.ppc_stats``, and return the figure."""
    beetles = sorted(within["beetle"].unique(), key=int)
    fig = plt.figure(figsize=(7.2, 4.6))
    grid = fig.add_gridspec(2, 4, height_ratios=[0.42, 2.2], wspace=0.28, hspace=0.80,
                            left=0.075, right=0.985, top=0.895, bottom=0.16)
    group_mu, group_R = fig.add_subplot(grid[0, 0:2]), fig.add_subplot(grid[0, 2:4])
    panels = {(quantity, condition): fig.add_subplot(grid[1, column]) for column, (quantity, condition)
              in enumerate((("mu", "off"), ("mu", "on"), ("R", "off"), ("R", "on")))}

    for ax, quantity in ((group_mu, "mu"), (group_R, "R")):
        for row in between.itertuples():
            if quantity == "R" or row.condition == "on":
                draw_ppc_row(ax, row, ["on", "off"].index(row.condition), quantity)
        ax.set(ylim=(1.5, -0.5), yticks=[0, 1], yticklabels=["On", "Off"])
    for ax, label in ((group_mu, "Mean direction"), (group_R, "Mean resultant length")):
        ax.set_xlabel(label)

    for (quantity, condition), ax in panels.items():
        for row in within[within["condition"] == condition].itertuples():
            draw_ppc_row(ax, row, beetles.index(row.beetle), quantity)
        ax.set(ylim=(len(beetles) - 0.5, -0.5), yticks=range(len(beetles)))
        ax.set_yticklabels(beetles if (quantity, condition) == ("mu", "off") else [])
        ax.set_title(f"Light {condition}")
    panels["mu", "off"].set_ylabel("Individual")

    # One heading per level, centered above its row.
    center = 0.5 * (group_mu.get_position().x0 + group_R.get_position().x1)
    for ax, heading in ((group_mu, "Population level"), (panels["mu", "off"], "Individual level")):
        fig.text(center, ax.get_position().y1 + 20 / 72 / fig.get_figheight(), heading,
                 fontsize=9, ha="center", va="bottom")

    for letter, ax in zip("abcdef", (group_mu, group_R, *panels.values())):
        plots.despine(ax)
        restore_ticks(ax)
        ax.annotate(letter, (0, 1), (-14, 5), xycoords="axes fraction", textcoords="offset points",
                    fontsize=9, fontweight="bold", ha="left", va="bottom")
    for ax in (group_mu, panels["mu", "off"], panels["mu", "on"]):
        ax.set(xlim=(0, 360), xticks=[0, 90, 180, 270, 360] if ax is group_mu else [0, 180, 360])
        ax.xaxis.set_major_formatter("{x:g}°")
    group_R.set(xlim=(0, 1), xticks=[0, 0.5, 1])
    lowest = min(within["R_low"].min(), within["R_observed"].min())
    for condition in ("off", "on"):
        panels["R", condition].set_xlim(np.floor(lowest * 10) / 10, 1)

    for left, right, label in ((panels["mu", "off"], panels["mu", "on"], "Mean direction"),
                               (panels["R", "off"], panels["R", "on"], "Mean resultant length")):
        center = 0.5 * (left.get_position().x0 + right.get_position().x1)
        fig.text(center, 0.095, label, ha="center", va="top")
    fig.legend(handles=[
        Line2D([], [], marker="o", ls="none", mfc="white", mec="0.25", ms=4, label="Data"),
        Line2D([], [], marker="o", color="0.25", ms=4, lw=1, label="Model"),
    ], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
    return fig


# ---------------------------------------------------------------------------
# Leave-one-beetle-out comparison of the light model with the baseline.
# ---------------------------------------------------------------------------
def plot_group_loo_comparison(table, results, *, save=True,
                         save_path="figures/beetles/loio_elpd.pdf"):
    """(a) LOIO ELPD of each model, drawn as panel g of the publication
    figure (each model's ELPD ± 1 SE, or the paired differences from the
    best model where those intervals overlap); (b) each beetle's ELPD
    difference, the first model minus the last one in ``results``. ``table``
    and ``results`` are the outputs of ``posthoc.group_loo_comparison``."""
    from . import figures

    names = list(results)
    light, base = results[names[0]], results[names[-1]]
    summary = figures.group_loo_summary_from_results(results)
    fig = plt.figure(figsize=(6.4, 1.9))
    figures.draw_group_loo(fig, (0.2, 0.24, 0.24, 0.56), summary)
    b = fig.add_axes((0.62, 0.24, 0.36, 0.56))
    individual = np.array([int(g) for g in light.groups])
    order = np.argsort(individual)
    individual, diff = individual[order], (light.elpd_i - base.elpd_i)[order]
    b.axhline(0.0, color=MUTED, lw=0.7, zorder=1)
    b.vlines(individual, 0, diff, color=DIFFERENCE, linewidth=1.5, zorder=2)
    b.scatter(individual, diff, color=DIFFERENCE, s=26, zorder=3, edgecolor="white", linewidth=0.45)
    b.set_xticks(individual)
    b.set_xlim(individual.min() - 0.6, individual.max() + 0.6)
    b.set_xlabel("Individual", fontsize=8, color=INK)
    b.set_ylabel("ELPD difference\n(from no treatment)", fontsize=8, color=INK)
    b.tick_params(length=3, width=0.7, direction="out", labelsize=8, colors=INK)
    b.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace("-", "−")))
    plots.despine(b)
    for spine in ("left", "bottom"):
        b.spines[spine].set_linewidth(0.7)
        b.spines[spine].set_color(INK)
    b.grid(False)
    for x, letter, title in ((0.015, "a", "Model comparison"), (0.53, "b", "Per-individual difference")):
        figures.panel_heading(fig, x, 0.95, letter, title, x + 0.035, align="left")
    _save(fig, save, save_path)
    return fig
