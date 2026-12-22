"""Paper figure comparing kappa with other measures of circular concentration.

Every panel is computed here, from an exact formula or a seeded simulation.
The script reads no data and no fits::

    python notebooks/kappa_reference_figure.py --output-dir OUT [--font-dir /path/to/arial]

* **a** mean vector length, ``rho = I1(kappa) / I0(kappa)``.
* **b** circular SD, ``sqrt(-2 log rho)``.
* **c** circular SD against the ordinary (normal) SD of the same angles in
  (-180°, 180°]. Line: exact, from the Fourier series of the von Mises
  density. Points: the ordinary SD of ``N_DRAWS`` random draws per kappa.
* **d** for each reference kappa, the density, the mean vector, one circular
  SD either side of the mean, an example sample of ``N_SAMPLE`` angles, and
  the interval holding 95% of the mean angles of ``N_DATASETS`` simulated
  samples of that size. The interval is centred on the true mean, because
  the distribution is symmetric. The example samples share one set of
  uniform random numbers, passed through each distribution's quantile
  function, so they differ only in kappa.
* **e** probability of one observation within 5° of the mean.

``kappa_reference_points.json`` records the settings and every number shown.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import Circle, Polygon  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import ive  # noqa: E402
from scipy.stats import vonmises  # noqa: E402

KAPPAS = (0, 0.1, 0.3, 0.5, 1, 3, 5, 10, 30, 50, 100)
SEED = 2026
N_DRAWS = 10_000      # panel c, draws per kappa
N_SAMPLE = 20         # panel d, angles per sample
N_DATASETS = 400_000  # panel d, simulated samples per kappa
SECTOR = 5            # panel e, half-width in degrees
SD_GAP = 5            # panel c, tolerance in degrees

ORANGE, RED, GREEN, BLUE = "#de8f05", "#b73527", "#029e73", "#0173b2"
GREEN_TEXT, INK, AXIS, MUTED, GRID = "#027b5a", "#232323", "#343536", "#515457", "#e6e9ea"
WIDTH, HEIGHT = 535, 524  # points


# ---------------------------------------------------------------------------
# numbers
# ---------------------------------------------------------------------------
def mean_length(kappa):
    return ive(1, kappa) / ive(0, kappa)


def circular_sd(kappa):
    """Circular SD in degrees."""
    return np.rad2deg(np.sqrt(-2 * np.log(mean_length(kappa))))


def normal_sd(kappa, terms=400):
    """Ordinary SD, in degrees, of von Mises angles in (-180°, 180°]."""
    j = np.arange(1, terms + 1)
    ratio = ive(j, np.asarray(kappa, float)[..., None]) / ive(0, kappa)[..., None]
    var = np.pi**2 / 3 + 4 * np.sum((-1.0) ** j / j**2 * ratio, axis=-1)
    return np.rad2deg(np.sqrt(var))


def density(theta, kappa):
    return np.exp(kappa * (np.cos(theta) - 1)) / (2 * np.pi * ive(0, kappa))


def sector_probability(kappa):
    half = np.deg2rad(SECTOR)
    return SECTOR / 180 if kappa == 0 else float(
        vonmises.cdf(half, kappa) - vonmises.cdf(-half, kappa))


def mean_angle_interval(kappa, rng, batch=50_000):
    """Half-width, in degrees, holding 95% of the simulated mean angles."""
    means = []
    for _ in range(N_DATASETS // batch):
        total = np.exp(1j * rng.vonmises(0, kappa, (batch, N_SAMPLE))).sum(axis=1)
        means.append(np.angle(total))
    return float(np.rad2deg(np.quantile(np.abs(np.concatenate(means)), 0.95)))


def compute():
    draws_rng, sample_rng, interval_rng = (
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(3))
    uniform = sample_rng.uniform(size=N_SAMPLE)
    rows = []
    for k in KAPPAS:
        sample = 2 * np.pi * uniform - np.pi if k == 0 else vonmises.ppf(uniform, k)
        row = {"kappa": k, "mean_vector_length": float(mean_length(k)),
               "sector_probability": sector_probability(k),
               "mean_angle_95_half_width": mean_angle_interval(k, interval_rng),
               "sample_degrees": np.rad2deg(sample).tolist()}
        if k > 0:
            row |= {"circular_sd": float(circular_sd(k)),
                    "normal_sd_exact": float(normal_sd(np.float64(k))),
                    "normal_sd_simulated": float(np.rad2deg(np.std(
                        draws_rng.vonmises(0, k, N_DRAWS), ddof=1)))}
        rows.append(row)
    gap = brentq(lambda k: circular_sd(k) - normal_sd(np.float64(k)) - SD_GAP, 0.3, 1)
    return {
        "settings": {"seed": SEED, "draws_per_kappa": N_DRAWS, "sample_size": N_SAMPLE,
                     "simulated_samples_per_kappa": N_DATASETS},
        "kappa_at_circular_sd_90": brentq(lambda k: circular_sd(k) - 90, 0.3, 1),
        "sd_gap": {"degrees": SD_GAP, "kappa": gap, "circular_sd": float(circular_sd(gap)),
                   "normal_sd": float(normal_sd(np.float64(gap)))},
        "reference": rows,
    }


# ---------------------------------------------------------------------------
# drawing
# ---------------------------------------------------------------------------
def panel_title(fig, x, y, letter, title):
    fig.text(x / WIDTH, 1 - y / HEIGHT, f"{letter}.", size=14.5, weight="bold", color=INK)
    fig.text((x + 16) / WIDTH, 1 - y / HEIGHT, title, size=11, color=INK)


def chart(fig, box, xlim, ylim, xticks, yticks, xlabel, minor=(), log=True, unit=""):
    """Axes at ``box`` = (left, top, right, bottom) in points from the top left."""
    left, top, right, bottom = box
    ax = fig.add_axes([left / WIDTH, 1 - bottom / HEIGHT,
                       (right - left) / WIDTH, (bottom - top) / HEIGHT])
    if log:
        ax.set_xscale("log")
    ax.set(xlim=xlim, ylim=ylim)
    ax.set_xticks(xticks, [f"{t:g}{'' if log else '°'}" for t in xticks])
    ax.set_xticks(minor, [""] * len(minor), minor=True)
    ax.set_yticks(yticks, [f"{t:g}{unit}" for t in yticks])
    ax.set_xlabel(xlabel, size=9.5, color=INK, labelpad=3)
    ax.tick_params(length=3, width=0.6, color=AXIS, labelcolor=INK, labelsize=8.6, pad=2)
    ax.tick_params(which="minor", length=1.8, width=0.5, color=MUTED)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set(linewidth=0.7, color=AXIS)
    ax.grid(axis="y", color=GRID, lw=0.55)
    ax.set_axisbelow(True)
    return ax


def dots(ax, x, y, color):
    ax.plot(x, y, "o", ms=5, mfc=color, mec="white", mew=0.6, clip_on=False, zorder=5)


def guide(ax, x, y, **kw):
    ax.plot(x, y, color="#81888d", lw=0.65, ls=(0, (4, 3)), zorder=1, **kw)


def draw_ring(ax, cx, cy, row, radius=23.7, scale=9.42):
    """One reference distribution, centred at (cx, cy), with 0° at the top."""
    def xy(deg, r):
        a = np.deg2rad(deg)
        return cx + r * np.sin(a), cy - r * np.cos(a)

    kappa, rho = row["kappa"], row["mean_vector_length"]
    deg = np.linspace(-180, 180, 1441)
    outline = radius + scale * density(np.deg2rad(deg), kappa)
    ax.add_patch(Polygon(np.column_stack(xy(deg, outline)), fc="#e1f2ed", ec=GREEN, lw=1.2))
    ax.add_patch(Circle((cx, cy), radius, fc="white", ec=AXIS, lw=0.7))
    if kappa > 0:
        for side in (-1, 1):
            ax.plot(*zip((cx, cy), xy(side * row["circular_sd"], 32)), color=RED, lw=0.9,
                    ls=(0, (2.5, 2.3)))
    arc = np.linspace(-1, 1, 361) * row["mean_angle_95_half_width"]
    ax.plot(*xy(arc, max(33, outline.max() + 5)), color=ORANGE, lw=1.75)
    if kappa == 0:
        ax.plot(cx, cy, "o", ms=3.8, color=ORANGE, mew=0)
    else:
        tip = rho * radius
        head = min(4.4, 0.65 * tip)
        ax.plot([cx, cx], [cy, cy - tip + 0.8 * head], color=ORANGE,
                lw=min(1.8, 0.75 * head), solid_capstyle="round", zorder=4)
        ax.add_patch(Polygon([(cx, cy - tip), (cx - 0.48 * head, cy - tip + head),
                              (cx + 0.48 * head, cy - tip + head)], fc=ORANGE, lw=0, zorder=4))
    # stack angles that fall into the same 5° bin outward from the ring
    bins, counts = np.unique(np.round(np.array(row["sample_degrees"]) / 5) % 72,
                             return_counts=True)
    for b, n in zip(bins, counts):
        ax.plot(*xy(5 * b, radius + 2.58 * np.arange(n)), "o", ms=2.95, mfc=BLUE,
                mec="white", mew=0.24, zorder=6)
    below = cy + 43 if cy < 300 else cy + 36
    ax.text(cx, below, f"κ = {kappa:g}", ha="center", size=10.3, color=INK)
    sd = "SD unbounded" if kappa == 0 else f"SD {row['circular_sd']:.0f}°"
    ax.text(cx, below + 11.5, f"Length {rho:.3f}    {sd}", ha="center", size=8.15, color=MUTED)


def draw(numbers):
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42})
    fig = plt.figure(figsize=(WIDTH / 72, HEIGHT / 72))
    rows = [r for r in numbers["reference"] if r["kappa"] > 0]
    k_ref = np.array([r["kappa"] for r in rows])
    grid = np.geomspace(0.1, 100, 400)
    decades, minor = (0.1, 0.3, 1, 3, 10, 30, 100), (0.5, 5, 50)

    panel_title(fig, 4, 14, "a", "Mean vector length")
    ax = chart(fig, (29, 31, 164, 136), (0.1, 100), (0, 1), decades,
               (0, 0.25, 0.5, 0.75, 1), "Concentration κ", minor)
    top = float(mean_length(10))
    guide(ax, [0.1, 10, 10], [top, top, 0])
    guide(ax, [0.1, 0.85], [0.05, 0.05])
    ax.text(0.123, 0.845, "0.95", size=8.7, color=MUTED)
    ax.text(0.9, 0.027, "0.05", size=8.7, color=MUTED)
    ax.plot(grid, mean_length(grid), color=ORANGE, lw=1.85, clip_on=False)
    dots(ax, k_ref, mean_length(k_ref), ORANGE)

    panel_title(fig, 178, 14, "b", "Circular SD")
    ax = chart(fig, (206, 31, 341, 136), (0.1, 100), (0, 150), decades,
               range(0, 151, 30), "Concentration κ", minor, unit="°")
    k90 = numbers["kappa_at_circular_sd_90"]
    guide(ax, [0.1, k90, k90], [90, 90, 0])
    ax.text(k90 * 1.22, 98.5, f"κ = {k90:.2f}", size=8.6, color=MUTED)
    ax.plot(grid, circular_sd(grid), color=RED, lw=1.85, clip_on=False)
    dots(ax, k_ref, circular_sd(k_ref), RED)

    panel_title(fig, 355, 14, "c", "Circular vs. normal SD")
    ax = chart(fig, (383, 31, 518, 136), (0, 180), (0, 180), range(0, 181, 30),
               range(0, 181, 30), "Normal SD", log=False, unit="°")
    line = np.array([0, 180])
    ax.fill_between(line, line - SD_GAP, line + SD_GAP, color="#e1e4e6", lw=0)
    ax.plot(line, line, color="#81888d", lw=0.8, ls=(0, (3, 2.5)))
    ax.text(8, 161, f"Same SD ± {SD_GAP}°", size=8.7, color=MUTED)
    gap = numbers["sd_gap"]
    guide(ax, [0, gap["normal_sd"], gap["normal_sd"]], [gap["circular_sd"]] * 2 + [0])
    ax.text(gap["normal_sd"] + 6, gap["circular_sd"] - 18, f"κ = {gap['kappa']:.2f}",
            size=8.6, color=MUTED)
    wide = np.geomspace(0.04, 100, 400)
    ax.plot(normal_sd(wide), circular_sd(wide), color=RED, lw=1.85)
    dots(ax, [r["normal_sd_simulated"] for r in rows], circular_sd(k_ref), RED)

    canvas = fig.add_axes([0, 0, 1, 1], facecolor="none")
    canvas.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    canvas.axis("off")
    panel_title(fig, 4, 191, "d", "Reference distributions")
    y = 187.5
    canvas.plot(163.5, y, "o", ms=4.2, color=BLUE, mew=0)
    canvas.annotate("", (219, y), (202, y), arrowprops=dict(
        arrowstyle="-|>,head_width=0.16,head_length=0.36", color=ORANGE, lw=1.75,
        shrinkA=0, shrinkB=0))
    canvas.plot([285, 299], [y, y], color=ORANGE, lw=1.75)
    canvas.plot([366, 382], [y, y], color=RED, lw=0.9, ls=(0, (2.5, 2.3)))
    canvas.plot([434, 450], [y, y], color=GREEN, lw=1.5)
    for x, label in ((170, "Data"), (222, "Mean vector"), (304, "95% interval"),
                     (386, "±1 SD"), (454, "Density")):
        canvas.text(x, 190.5, label, size=8.65, color=INK)
    centres = [(x, cy) for cy in (238, 339, 467) for x in (62, 194, 327, 460)]
    for (cx, cy), row in zip(centres, numbers["reference"]):
        draw_ring(canvas, cx, cy, row)

    panel_title(fig, 397, 410, "e", f"Probability within ±{SECTOR}°")
    ax = chart(fig, (419, 424, 522, 495), (0.01, 100), (0, 0.7), (0.01, 0.1, 1, 10, 100),
               (0, 0.2, 0.4, 0.6), "Concentration κ",
               (0.03, 0.05, 0.3, 0.5, 3, 5, 30, 50))
    ax.axhline(SECTOR / 180, color=MUTED, lw=0.8, ls=(0, (3, 2)))
    ax.text(0.012, 0.087, "Uniform", size=8.3, color=MUTED)
    grid = np.geomspace(0.01, 100, 300)
    ax.plot(grid, [sector_probability(k) for k in grid], color=GREEN, lw=1.85, clip_on=False)
    dots(ax, k_ref, [r["sector_probability"] for r in rows], GREEN)
    for r in rows:
        if r["kappa"] >= 5:
            ax.annotate(f"{r['sector_probability']:.3f}", (r["kappa"], r["sector_probability"]),
                        (-4.5, 6 if r["kappa"] == 10 else 1), textcoords="offset points", ha="right", size=8.15,
                        color=GREEN_TEXT)
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--font-dir", type=Path, default=None,
                    help="directory with Arial .ttf files")
    args = ap.parse_args(argv)
    if args.font_dir:
        for path in sorted(args.font_dir.glob("*.[tT][tT][fF]")):
            font_manager.fontManager.addfont(str(path))
    font_manager.findfont(font_manager.FontProperties(family="Arial"),
                          fallback_to_default=False)

    numbers = compute()
    fig = draw(numbers)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    stem = args.output_dir / "kappa_reference_points"
    fig.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": None})
    fig.savefig(stem.with_suffix(".png"), dpi=240, metadata={"Software": None})
    plt.close(fig)
    stem.with_suffix(".json").write_text(json.dumps(numbers, indent=1) + "\n")


if __name__ == "__main__":
    main()
