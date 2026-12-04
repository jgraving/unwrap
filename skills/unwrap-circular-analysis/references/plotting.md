# Plotting results

These conventions come from unwrap's study figures (the beetle figure in
`notebooks/beetles_plots.py` is the reference) and the documentation
figures. Follow them unless the user has a house style of their own.

## Principles

1. **Distributions of angles go on the circle; use common sense for the
   rest.** Use a polar plot when the figure shows how one or more angles
   are distributed: raw headings, a posterior or predictive density of a
   direction, a contrast, the joint `(mu, kappa)` posterior. Use linear
   axes for quantities that are not angles (`kappa`, mean resultant length,
   ELPD, mixture weights) and for anything plotted *against* a non-angular
   variable: a heading against a continuous predictor goes on a scatter
   with the predictor on x and the wrapped heading on y (label the ends
   ±180° and note that they meet), and estimates compared across many
   animals or conditions go on a point-and-error-bar plot. Never map a
   predictor or a group index to the radius of a polar plot.
2. **Compass orientation by default.** Zero at the top, clockwise
   (`set_theta_zero_location("N")`, `set_theta_direction(-1)`), unless the
   study's own convention differs. Label the zero (cue, goal, north) and
   say in the caption which convention is used.
3. **Ring plots, not fisheye plots.** Draw a density over direction
   outward from a base ring at radius 1, `r = 1 + scale * density`, never
   from the centre. With a radial axis that starts at zero, equal
   differences in density near the centre cover far less area than near
   the rim, which distorts the shape. Observations sit on an outer rim
   (radius about 2) as dots.
4. **Intervals are 90% HDIs.** On the circle, draw them as **capped arcs**
   just outside the curve; on a linear axis, as a point (posterior mean or
   median) with capped error bars. Compute circular HDIs on the circle
   (`unwrap.circular.circ_hdi(draws, prob=0.9)` or
   `circ_hdi_centered(draws, prob=0.9)`; both default to 0.95, so pass the
   probability). State the interval in the caption.
5. **Priors and posteriors in parameter space.** Show the prior and
   posterior of `(mu, kappa)` as distributions over the parameters: `mu`
   as a ring plot, `kappa` on a linear axis, and the joint as a polar
   scatter with `mu` as the angle and `kappa` as the radius (`kappa = 0`
   on the inner ring). Do not multiply densities on the circle to "show"
   Bayes' rule; a prior over parameters is not a density of headings. To
   show what parameters imply for headings, draw a few dozen prior or
   posterior draws as thin von Mises curves, or the posterior predictive.
6. **Clean style.** Arial (see `AGENTS.md`; never a fallback font). Thin
   0.6 pt axes, outward ticks, no grid, no top or right spines, no chart
   frame on polar plots, white background, frameless legends. Lines about
   1.5 to 2 pt for curves, fills at alpha 0.22.
7. **One colour per role, kept across every figure:**

   | Role | Colour |
   | --- | --- |
   | Reference condition, prior, population | grey `#9e9e9e` |
   | Treatment or cue on, likelihood, new observations | amber `#f4a300` |
   | Posteriors and fitted estimates | blue `#2f64ad` |
   | Observed headings | dark grey `#3a3a3a` |
   | Text | `#222222`; secondary text `#6b6b6b` |
   | Rims and guide circles | `#c8c8c8` |

   For more than two conditions, keep grey for the reference and add
   colour-blind-safe hues; do not reuse blue for anything but estimates.
8. **Save vector and raster.** PDF or SVG for the manuscript (with
   `pdf.fonttype = 42` so text stays text), plus a PNG for review. Record
   the script and seed that made each figure.

## Which figure for which result

| Result | Figure |
| --- | --- |
| Raw data | Rim dots per condition, one panel per animal for repeated measures (small multiples), with a marker for each animal's circular mean. |
| Population mean direction per condition | Ring plot of the posterior of `mu` per condition (grey vs amber), each with a capped 90% HDI arc; animal means as rim dots. |
| Directional consistency | `kappa` or mean resultant length per condition on a linear axis, point and 90% HDI. Report within-animal and between-animal consistency as separate panels. |
| Treatment contrast in direction | Wrapped difference per draw, as a ring plot centred on zero or a linear axis in degrees from −180° to 180°, with the 90% HDI and a reference line at zero. |
| Continuous predictor | Predictor on x, wrapped heading on y (−180° to 180°), observations as dots, the posterior mean direction line and the 90% band, drawn with ±360° copies so they wrap through the seam; below it `kappa(x)` or MRL(x) on a shared x axis. |
| GLMM individual effects | One ring per animal, or arrows from each animal's raw circular mean to its pooled estimate (shrinkage). |
| Posterior predictive check | Observed circular mean and mean resultant length per condition (and per animal) against the distribution over replicated datasets. Use a ring histogram for the circular mean and a linear histogram for MRL. |
| Mixtures | Each component as its own ring curve, weighted, plus their sum; weights and component `kappa` on linear axes. |
| Model comparison | ELPD differences with standard errors on a linear axis, the best model at zero; flag Pareto-k > 0.7. |
| Prior predictive check | Distribution of within-experiment mean resultant length across simulated experiments (linear histogram). |

## Python template

```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties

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
```

Densities of posterior draws on the circle: `unwrap.circular.von_mises_kde(draws, theta, kappa_bw)`.

## R template (ggplot2)

Shift densities onto the base ring yourself and keep the radial axis from
zero, so the same ring geometry holds in `coord_polar`:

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
