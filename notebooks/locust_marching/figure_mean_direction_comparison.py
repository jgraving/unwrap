#!/usr/bin/env python3
"""Supplementary figure: the locust order and density model with one mean
direction shared by all individuals (the shared-direction model) against the
full model, in which every individual has its own mean direction.

Both models are scored by PSIS leave-one-individual-out: the log predictive
density of all headings of each held-out individual, so their scores compare
directly. The figure shows

* a, the ELPD of all five specifications of both models, as the difference
  from the full Density × Order model;
* b, the same difference for each individual, full minus shared-direction,
  under Density × Order; and
* c, the shared-direction model's predictive density, drawn as in the paper
  figure.

    python notebooks/locust_marching/figure_mean_direction_comparison.py \\
        --shared-scores <json> --full-scores <csv> --fit <locust_density_hier.nc> \\
        --output-dir <dir>
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.transforms import Bbox

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from unwrap.circular import vonmises_logpdf  # noqa: E402

from locust_marching import figures as F  # noqa: E402

STEM = "locust_mean_direction_comparison"
#: Specifications from top to bottom, in the paper figure's order.
SPECIFICATIONS = ("Density × Order", "Density + Order", "Order", "Density", "Intercept-only")
BEST = SPECIFICATIONS[0]
FULL_COLOR, SHARED_COLOR = "#2f64ad", "#7f7f7f"
#: Right and bottom edges of the drawn part of the page, in points from its
#: top left.
RIGHT, BOTTOM = 526.0, 444.0

CAPTION = (
    "What a mean direction for each individual adds to the locust model. In the "
    "shared-direction model, all individuals have the same mean direction for "
    "each stimulus and differ only in concentration. In the full model, used in "
    "the main figure, each individual also has its own mean direction. "
    "(a) PSIS leave-one-individual-out ELPD of the five specifications of each "
    "model, as the difference from the full Density × Order model, with bars of "
    "±1 standard error of the paired difference across the 444 individuals. "
    "For the shared-direction model, 1 to 5 individuals per specification have "
    "a Pareto k above 0.7, so their scores are less reliable; the full model "
    "has none. "
    "(b) Difference in held-out ELPD for each individual, ranked (full model "
    "minus shared-direction model, both Density × Order). Individuals in blue "
    "are predicted better by the full model, those in gray by the "
    "shared-direction model. "
    "(c) Posterior predictive density of the shared-direction model at the "
    "march direction, for an individual with its concentration offset at zero, "
    "against order (left, one curve per density) and density (right, one curve "
    "per order). Curves are posterior means with 90% highest-density "
    "intervals, and the dashed line marks the uniform density 1/(2π). Rings "
    "show the whole predictive density at three points of the darkest curve, "
    "with the march direction to the right. This density combines how "
    "concentrated each individual's headings are with how closely the "
    "individuals' mean directions agree, which the full model separates.")


def model_differences(shared, full):
    """Each specification's summed ELPD difference from the
    :data:`BEST` full model and its paired standard error, by model."""
    reference = np.asarray(full[BEST], float)
    rows = {}
    for label, scores in (("full", full), ("shared", shared)):
        for name in SPECIFICATIONS:
            d = np.asarray(scores[name], float) - reference
            if not np.isfinite(d).all():
                raise ValueError(f"Invalid individual scores: {label} {name}")
            rows[label, name] = (float(d.sum()), float(d.std(ddof=1) * len(d) ** .5))
    return rows


def shared_statistics(post):
    """The curves and rings of the shared-direction model, in the form that
    :func:`figures.draw_level_curves` draws."""
    def density(order, dens, theta=0.0):
        mu, kappa = F.reference_parameters(post, order, dens)
        pdf = np.exp(vonmises_logpdf(theta, mu, kappa))
        low, high = F.hdi(pdf, .90)
        return {"mean": pdf.mean(axis=0), "low": low, "high": high}

    order_grid, density_grid = np.linspace(0, 1, 101), np.geomspace(1, 64, 101)
    return {"order_grid": order_grid, "density_grid": density_grid, "shared": {
        "over_order": [density(order_grid, d) for d in F.DENSITY_LEVELS],
        "over_density": [density(o, density_grid) for o in F.ORDER_LEVELS],
        "rings": {key: [{"order": o, "density": d, **density(o, d, F.RING_THETA[None])}
                        for o, d in conditions] for key, conditions in F.RINGS.items()}}}


def _title(fig, letter, x, y, center, text):
    F.panel_letter(fig, x, y, letter)
    F.page_text(fig, center, y + 3, text, ha="center", va="top", fontsize=11, weight="bold")


def draw(shared, full, stats):
    """The figure, on the upper part of a page of the paper figure."""
    fig = F.new_page()
    _title(fig, "a", 8, 14, 168, "Model comparison")
    ax = F.axes_at(fig, 88, 44, 160, 128)
    F.style_axis(ax)
    rows = model_differences(shared, full)
    for (label, name), (delta, se) in rows.items():
        y = len(SPECIFICATIONS) - 1 - SPECIFICATIONS.index(name)
        ax.errorbar(delta, y, xerr=se, ms=5.7, capsize=3, elinewidth=1.1, capthick=1,
                    fmt="o" if label == "full" else "s",
                    color=FULL_COLOR if label == "full" else SHARED_COLOR,
                    label={"full": "Full model", "shared": "Shared-direction model"}[label]
                    if name == BEST else None)
    ax.axvline(0, lw=.8, color=F.MUTED, ls=(0, (4, 3)))
    ax.set_yticks(range(5), [""] * 5)
    for i, name in enumerate(SPECIFICATIONS[::-1]):
        F.draw_model_name(ax, i, name)
    ax.set_ylim(-.5, 4.5)
    lo = min(delta - se for delta, se in rows.values())
    hi = max(delta + se for delta, se in rows.values())
    ax.set_xlim(lo - .05 * (hi - lo), hi + .05 * (hi - lo))
    ax.set_xticks([t for t in range(-10000, 1, 2000) if t > lo])
    ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}".replace("-", "\N{MINUS SIGN}"))
    ax.set_xlabel("ELPD difference", labelpad=4)
    ax.legend(loc="upper center", bbox_to_anchor=(.4, -.26), ncols=2, frameon=False,
              fontsize=9, handlelength=1.4, handletextpad=.4, columnspacing=1.2, borderpad=0)

    _title(fig, "b", 268, 14, 414, "Individual-level prediction")
    v = np.sort(np.asarray(full[BEST], float) - np.asarray(shared[BEST], float))[::-1]
    better = int((v > 0).sum())
    ax = F.axes_at(fig, 314, 44, 200, 128)
    F.style_axis(ax)
    for part, start, color in ((v[:better], 0, FULL_COLOR), (v[better:], better, SHARED_COLOR)):
        ax.stairs(part, np.arange(start, start + len(part) + 1), baseline=0, fill=True,
                  color=color, lw=0)
    ax.axhline(0, lw=.8, color=F.MUTED, ls=(0, (4, 3)))
    ax.set_xlim(-6, len(v))  # keeps the first bar clear of the axis line
    ax.set_ylim(min(-.06 * v[0], 1.1 * v[-1]), 1.06 * v[0])
    ax.set_xticks(range(0, len(v) + 1, 100))
    ax.text(.98, .86, f"{better} better with the full model", transform=ax.transAxes,
            ha="right", va="center", color=FULL_COLOR)
    ax.text(.98, .74, f"{len(v) - better} better with the shared-direction model", transform=ax.transAxes,
            ha="right", va="center", color="#6f6f6f")
    ax.set_xlabel("Individuals (ranked)", labelpad=4)
    ax.set_ylabel("ELPD difference", labelpad=4)

    width, step, left, top = 160, 178, 88, 302
    _title(fig, "c", 8, 227, left + (step + width) / 2, "Predictions of the shared-direction model")
    highest = max(curve["high"].max() for key in ("over_order", "over_density")
                  for curve in stats["shared"][key])
    F.draw_level_curves(fig, stats, "shared", left, top, max(1.2, 1.04 * highest),
                        width=width, step=step, key_at=(442, 244))
    F.add_compact_unit_label(fig, left - 28, F.PAGE_HEIGHT - (top + F.LEVEL_HEIGHT / 2),
                             "Predictive density", "rad", -1, fontsize=9, rotation=90)
    return fig


def save(fig, output):
    """Write the drawn part of the page as PDF and PNG."""
    output.mkdir(parents=True, exist_ok=True)
    box = Bbox([[0, (F.PAGE_HEIGHT - BOTTOM) / 72], [RIGHT / 72, F.PAGE_HEIGHT / 72]])
    fig.savefig(output / f"{STEM}.pdf", bbox_inches=box, facecolor="white",
                metadata={"CreationDate": None, "Creator": "unwrap figure_mean_direction_comparison.py"})
    fig.savefig(output / f"{STEM}.png", bbox_inches=box, facecolor="white", dpi=200)


def load_scores(shared_path, full_path):
    """Both models' held-out scores by specification, on the same individuals."""
    import pandas as pd

    records = json.loads(Path(shared_path).read_text(encoding="utf-8"))["individuals"]
    shared = pd.DataFrame([r["elpd"] for r in records],
                         index=[int(r["animal_id"]) for r in records]).sort_index()
    full = pd.read_csv(full_path).set_index("animal_id").sort_index()
    full = full[[f"elpd_{name}" for name in SPECIFICATIONS]].set_axis(SPECIFICATIONS, axis=1)
    if not shared.index.equals(full.index):
        raise ValueError("The two models were scored on different individuals")
    return shared, full


def main(argv=None):
    import xarray as xr

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--shared-scores", type=Path, required=True)
    parser.add_argument("--full-scores", type=Path, required=True)
    parser.add_argument("--fit", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    shared, full = load_scores(args.shared_scores, args.full_scores)
    with xr.open_dataset(args.fit, group="posterior") as post:
        stats = shared_statistics(post)
    F.supp_resolve_fonts()
    with mpl.rc_context({**F.page_style(), "pdf.fonttype": 42}):
        save(draw(shared, full, stats), args.output_dir)
    for (label, name), (delta, se) in model_differences(shared, full).items():
        print(f"{label:5s} {name:16s} {delta:9.1f} ± {se:.1f}")


if __name__ == "__main__":
    main()
