# Plotting results

The house style comes from unwrap's study figures (the beetle figure,
`notebooks/beetle_light_pollution/plots.py`, is the reference). Use it unless the user has
their own. Aim for the figure a reader understands fastest. These are defaults to
adapt, not rules to apply mechanically.

## Choosing the axes

Use a **polar plot** when the thing being shown is a distribution over
direction: raw headings, the posterior of a mean direction, a predictive
distribution of headings. That is where the circle carries meaning.

Use **ordinary axes** for everything else, including:

- effects of a continuous predictor, with the predictor on x and the
  predicted mean direction (degrees) or `kappa` on y, with a 90% band
- contrasts, `kappa`, mean resultant length, mixture weights and ELPD
- many conditions or animals compared side by side

When a direction goes on a linear axis, the line and its interval must
not jump from the top of the plot to the bottom where they cross the
±180° seam. Use the package helpers rather than wrapping values yourself:
`unwrap.intervals.circular_band(draws)` gives a continuous centre line and
90% HDI band along the grid, and `unwrap.plots.plot_wrapped_band` draws
them on a one-turn axis, adding a copy shifted by a full turn wherever the
band leaves the window so it re-enters from the other edge. Place data
points with `unwrap.plots.wrap_into`. Choosing the window (`lower`) so
the data sit in the middle still helps readability.

## Polar plots

- Zero at the top and clockwise (compass), unless the study uses another
  convention. Label what zero is (north, the cue, the goal).
- Draw densities outward from a ring at radius 1 (`r = 1 + scale *
  density`), not from the centre. A radial axis that starts at zero
  shrinks everything near the middle and distorts the shape.
- Put observations as dots on an outer rim.
- Show 90% HDIs as capped arcs just outside the curve.

## Intervals

Use 90% HDIs throughout and say so in the caption. Compute them for
angles on the circle: `unwrap.intervals.circ_hdi(draws, prob=0.9)` or
`circ_hdi_centered(draws, prob=0.9)` (both default to 0.95). On ordinary
axes, show a point with capped error bars, or a shaded band along a
predictor.

## Priors and posteriors

Show priors and posteriors over the parameters themselves: `mu` as a
ring plot or a histogram in degrees, `kappa` on an ordinary axis, and the
joint as a scatter of draws. Do not multiply densities on the circle to
illustrate Bayes' rule, because a prior over `mu` is not a distribution of
headings. To show what the parameters imply for headings, draw a few
dozen draws as thin von Mises curves, or the posterior predictive.

## Style

- Arial only (see `AGENTS.md`), white background.
- 0.6 pt axes, outward ticks, no grid, no top or right spines, frameless
  legends. Curves about 1.5 to 2 pt, fills at alpha 0.22.
- Colours by role, the same in every figure:

  | Role | Colour |
  | --- | --- |
  | Reference condition, prior, population | grey `#9e9e9e` |
  | Treatment or cue on, likelihood, new observations | amber `#f4a300` |
  | Posteriors and fitted estimates | blue `#2f64ad` |
  | Observed headings | dark grey `#3a3a3a` |
  | Text, secondary text | `#222222`, `#6b6b6b` |
  | Rims and guide lines | `#c8c8c8` |

  With more than two conditions, keep grey for the reference and add
  colour-blind-safe hues.
- Save PDF or SVG (with `pdf.fonttype = 42`) plus a PNG, and keep the
  script and seed that made each figure.

## Common figures

| Result | Suggested figure |
| --- | --- |
| Raw data | Headings as rim dots, one small panel per animal when there are repeated measures. |
| Mean direction per condition | Ring plot of each condition's posterior with its HDI arc, and animal means as rim dots. |
| Consistency (`kappa`, MRL) | Point and 90% HDI per condition on ordinary axes, with within- and between-animal consistency in separate panels. |
| Difference in direction | Wrapped difference per draw on an ordinary axis in degrees, with the HDI and a line at zero. |
| Continuous predictor | Predictor on x, mean direction on y with a 90% band and the data as points, and `kappa` or MRL against the predictor in a second panel. |
| Individual effects (multilevel) | Each animal's estimate with its HDI on ordinary axes, or raw versus pooled means to show shrinkage. |
| Posterior predictive check | Observed circular mean and MRL against their distribution over replicated datasets, per condition and per animal. |
| Mixtures | The components and their weighted sum as ring curves, with weights and component `kappa` on ordinary axes. |
| Model comparison | ELPD differences with standard errors, best model at zero. Flag Pareto-k > 0.7. |
| Prior predictive check | Histogram of within-experiment MRL across simulated experiments. |

## Python template

```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from unwrap.intervals import circular_band
from unwrap.plots import plot_wrapped_band, wrap_into

GREY, AMBER, BLUE, DATA = "#9e9e9e", "#f4a300", "#2f64ad", "#3a3a3a"
INK, MUTED, RULE = "#222222", "#6b6b6b", "#c8c8c8"
BASE, RIM = 1.0, 2.0

font_manager.findfont(FontProperties(family="Arial"), fallback_to_default=False)
plt.rcParams.update({
    "font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.grid": False, "legend.frameon": False, "text.color": INK,
})

def ring_axes(fig, spec):
    ax = fig.add_subplot(spec, projection="polar")
    ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)
    ax.grid(False); ax.set_xticks([]); ax.set_yticks([])
    ax.spines["polar"].set_visible(False)
    t = np.linspace(0, 2 * np.pi, 361)
    for r in (BASE, RIM):
        ax.plot(t, np.full_like(t, r), color=RULE, lw=0.8, zorder=1)
    for a, s in zip((0, 90, 180, 270), ("0°", "90°", "180°", "−90°")):
        ax.text(np.deg2rad(a), RIM * 1.14, s, ha="center", va="center", color=MUTED, size=9)
    ax.set_ylim(0, RIM * 1.16)
    return ax

def ring_curve(ax, theta, density, color, scale=0.8):
    r = BASE + scale * density / density.max()
    ax.fill_between(theta, BASE, r, color=color, alpha=0.22, lw=0)
    ax.plot(theta, r, color=color, lw=1.8)

def hdi_arc(ax, lo, hi, r, color, cap=0.06):
    """Capped arc from lo to hi (radians, clockwise) at radius r."""
    t = lo + np.linspace(0, (hi - lo) % (2 * np.pi), 200)
    ax.plot(t, np.full_like(t, r), color=color, lw=1.4, solid_capstyle="butt")
    for e in (t[0], t[-1]):
        ax.plot([e, e], [r - cap, r + cap], color=color, lw=1.4)

def rim_points(ax, angles, color=DATA):
    ax.scatter(angles, np.full(len(angles), RIM), s=28, color=color,
               edgecolor="white", linewidths=0.6, zorder=6, clip_on=False)

def direction_vs_predictor(ax, x, mu_draws, x_obs=None, y_obs=None, lower=-180):
    """Mean direction against a continuous predictor, 90% HDI band, data points.

    mu_draws: (draws, len(x)) radians on an ordered grid x. The axis shows one
    turn from `lower`. Curves leaving the top re-enter at the bottom.
    """
    center, lo, hi = circular_band(mu_draws, prob=0.9)
    if x_obs is not None:
        ax.scatter(x_obs, wrap_into(np.rad2deg(y_obs), lower), s=10,
                   color=DATA, alpha=0.6, lw=0)
    plot_wrapped_band(ax, x, center, lo, hi, lower=lower, color=BLUE)
    ax.set_ylabel("Mean direction (°)")
```

Densities of posterior draws on the circle: `unwrap.vonmises.von_mises_kde(draws, theta, kappa_bw)`.

## R template (ggplot2)

For ordinary axes use `theme_unwrap()` with `geom_ribbon` and `geom_line`.
For a wrapped direction, unwrap the centre along the predictor, build the
band from wrapped deviations around it, then stack copies of the data
frame shifted by −360, 0 and +360 degrees (a `copy` column as the `group`)
and clip with `coord_cartesian(ylim = c(-180, 180), expand = FALSE)`, the
same approach as `plot_wrapped_band`. For a ring plot, add
1 to the density yourself and keep the radial axis starting at zero:

```r
library(ggplot2)
grey <- "#9e9e9e"; amber <- "#f4a300"; blue <- "#2f64ad"; data_col <- "#3a3a3a"

theme_unwrap <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3),     # about 0.6 pt
          axis.ticks = element_line(linewidth = 0.3),
          axis.ticks.length = unit(3, "pt"),              # outward
          legend.background = element_blank(),
          panel.grid = element_blank())
}

ring <- data.frame(theta = theta_deg, r = 1 + 0.8 * dens / max(dens))
ggplot(ring) +
  geom_ribbon(aes(theta, ymin = 1, ymax = r), fill = blue, alpha = 0.22) +
  geom_line(aes(theta, r), colour = blue, linewidth = 0.8) +
  geom_point(data = obs, aes(heading_deg, 2), colour = data_col) +
  scale_x_continuous(limits = c(-180, 180), breaks = c(0, 90, 180, -90)) +
  scale_y_continuous(limits = c(0, 2.3)) +
  coord_polar(start = 0, direction = 1) +   # 0 at the top, clockwise
  theme_void(base_family = "Arial")
```

Render with `ragg` (`ragg::agg_png`, or `knitr::opts_chunk$set(dev = "ragg_png")`)
and check that Arial resolves (`systemfonts::match_fonts("Arial")`).
