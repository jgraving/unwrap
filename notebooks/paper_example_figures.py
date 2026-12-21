"""Paper figures from the tools/paper_figures/ notebook, without the notebooks.

* ``vonmises_gaussian.pdf`` and ``link-functions-and-gradients.pdf``: the two
  cells of ``tools/paper_figures/von_mises_gaussian_comparison.ipynb``, ported verbatim
  (numpy / scipy / matplotlib only, no fits, no random numbers). Changes, for
  reproducibility only: rcParams start from matplotlib's defaults; the
  mathtext families not set by the notebook (sf, tt, cal) are Arial too and
  there is no mathtext fallback font, so nothing but Arial can be embedded;
  the PDFs are written into ``--output-dir`` without dates. The notebook's
  600 dpi PNG of the link figure is not written (the paper's PNG copy is a
  different render, 1584 x 1181 px).

* ``periwinkles_multipanel.pdf`` is NOT drawn here: it comes from the
  pinned fits of the periwinkle study,
  ``python notebooks/periwinkle_rotation/figures.py``. Asking for it with
  ``--only`` exits with an error that says so.

Usage::

    python notebooks/paper_example_figures.py --output-dir OUT --font-dir /path/to/arial \
        [--only vonmises_gaussian link-functions-and-gradients]

A ``paper_example_figures.json`` provenance file is written next to the figures.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
from importlib.metadata import version
from pathlib import Path

import sys

import matplotlib

if "ipykernel" not in sys.modules:  # keep a notebook's inline backend
    matplotlib.use("Agg")
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from scipy.special import i0 as bessel_i0  # noqa: E402

REPO = Path(__file__).resolve().parents[1]

FIGURES = ("vonmises_gaussian", "link-functions-and-gradients")
NOT_COVERED = {
    "periwinkles_multipanel": (
        "drawn from pinned fits by notebooks/periwinkle_rotation/figures.py "
        "(tools/reproduce_paper.py target periwinkle-rotation)"),
}

PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None,
                "Producer": None}
#: Applied after each cell's own rcParams update: the families the cells
#: leave at matplotlib's defaults (DejaVu / cursive) are set to Arial too.
ARIAL_MATHTEXT_EXTRA = {
    "font.sans-serif": ["Arial"],
    "mathtext.sf": "Arial",
    "mathtext.tt": "Arial",
    "mathtext.cal": "Arial",
    "mathtext.fallback": None,
}


class InputError(RuntimeError):
    """A required input is missing."""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def register_arial(font_dir: Path | None) -> list[str]:
    if font_dir is not None:
        files = sorted(p for p in Path(font_dir).iterdir() if p.suffix.lower() == ".ttf")
        if not files:
            raise InputError(f"no .ttf files in --font-dir {font_dir}")
        for f in files:
            font_manager.fontManager.addfont(str(f))
    used = []
    for style, weight in (("normal", "normal"), ("normal", "bold"), ("italic", "normal")):
        used.append(font_manager.findfont(
            font_manager.FontProperties(family="Arial", style=style, weight=weight),
            fallback_to_default=False))
    for path in used:
        if "arial" not in Path(path).name.lower():
            raise InputError(f"Arial did not resolve to an Arial file: {path}")
    return used


# ---------------------------------------------------------------------------
# tools/paper_figures/von_mises_gaussian_comparison.ipynb, cell 1 (verbatim up to saving)
# ---------------------------------------------------------------------------
def draw_vonmises_gaussian():
    """The von Mises vs normal figure in the paper's style; returns the
    figure."""
    mpl.rcdefaults()
    # ---- global style (Arial + transparent backgrounds) ----
    plt.rcParams.update({
        "font.family": "Arial",
        # Make mathtext look Arial-ish too
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    })

    mpl.rcParams.update(ARIAL_MATHTEXT_EXTRA)

    # ---- parameters ----
    kappas = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])[::-1]
    colors = plt.cm.cividis(np.linspace(0, 1, len(kappas)))
    theta = np.linspace(-np.pi, np.pi, 3000)  # master angle grid
    panel_labels = ["a.", "b.", "c.", "d."]

    def style_polar(ax, title, mu):
        ax.set_title(title, pad=16, fontsize=8, weight="bold")
        ax.grid(False)
        ax.set_xticks([0, np.pi/2, np.pi, 3*np.pi/2])
        ax.set_xticklabels(["0", "π/2", "±π", "-π/2"])
        ax.set_yticks([])
        ax.set_ylim(0, 3.4)
        ax.spines['polar'].set_visible(False)   # hide outer frame

        # transparent subplot (axes) background
        ax.set_facecolor("none")
        ax.patch.set_facecolor("none")
        ax.patch.set_alpha(0)

        # reference circles at r=1, r=2, and r=3
        t_ref = np.linspace(0, 2*np.pi, 721)
        ax.plot(t_ref, np.ones_like(t_ref), color="gray", linewidth=1.5, alpha=0.45, zorder=0)       # r=1
        ax.plot(t_ref, np.ones_like(t_ref) + 1, color="gray", linewidth=1.5, alpha=0.45, zorder=0)   # r=2
        ax.plot(t_ref, np.ones_like(t_ref) + 2, color="gray", linewidth=1.5, alpha=0.45, zorder=0)   # r=3

        # mean direction line
        rmax = ax.get_ylim()[1]
        ax.plot([mu, mu], [0, rmax], linestyle="--", linewidth=1.2, color="gray", alpha=0.9)

        # short tick marks at 4 angles
        tick_len = 0.08 * rmax
        for a in [0, np.pi/2, np.pi, 3*np.pi/2]:
            ax.plot([a, a], [rmax - tick_len, rmax], color="gray", linewidth=1)

    def von_mises_pdf(theta, mu, kappa):
        return np.exp(kappa*np.cos(theta - mu)) / (2*np.pi*bessel_i0(kappa))

    def gaussian_pdf_on_angle(theta, mu, kappa):
        sigma = 1/np.sqrt(kappa)  # match curvature of von Mises at the mode
        return (1/(sigma*np.sqrt(2*np.pi))) * np.exp(-0.5*((theta - mu)/sigma)**2)

    def plot_von_mises(ax, mu):
        for kappa, color in zip(kappas, colors):
            r = von_mises_pdf(theta, mu, kappa)
            ax.plot(theta, r + 1.0, color=color, linewidth=2, label=f"κ={kappa:g}")

    def plot_gaussian_nonwrapping(ax, mu):
        split_idx = np.searchsorted(theta, 0.0)
        for kappa, color in zip(kappas, colors):
            r = gaussian_pdf_on_angle(theta, mu, kappa) + 1.0
            ax.plot(theta[:split_idx], r[:split_idx], color=color, linewidth=2, label=f"κ={kappa:g}")
            ax.plot(theta[split_idx:], r[split_idx:], color=color, linewidth=2)

    # ---- figure ----
    fig = plt.figure(figsize=(5, 5), dpi=300)

    # transparent figure background
    fig.patch.set_facecolor("none")
    fig.patch.set_alpha(0)

    ax_vm_top  = fig.add_subplot(2, 2, 1, projection='polar')
    ax_g_top   = fig.add_subplot(2, 2, 2, projection='polar')
    ax_vm_bot  = fig.add_subplot(2, 2, 3, projection='polar')
    ax_g_bot   = fig.add_subplot(2, 2, 4, projection='polar')
    axes = [ax_vm_top, ax_g_top, ax_vm_bot, ax_g_bot]

    # ---- top row: μ = 0 ----
    mu_top = 0.0
    plot_von_mises(ax_vm_top, mu_top)
    plot_gaussian_nonwrapping(ax_g_top, mu_top)
    style_polar(ax_vm_top, "von Mises (μ = 0)", mu_top)
    style_polar(ax_g_top,  "Normal (μ = 0)",  mu_top)

    # ---- bottom row: μ = −π ----
    mu_bot = -np.pi
    plot_von_mises(ax_vm_bot, mu_bot)
    plot_gaussian_nonwrapping(ax_g_bot, mu_bot)
    style_polar(ax_vm_bot, "von Mises (μ = −π)", mu_bot)
    style_polar(ax_g_bot,  "Normal (μ = −π)",  mu_bot)

    # ---- add panel labels ----
    for ax, label in zip(axes, panel_labels):
        ax.text(-0.12, 1.5, label, transform=ax.transAxes,
                fontsize=12, fontweight="bold", va="top", ha="right")

    # ---- one shared legend on the right, closer ----
    handles, labels = ax_vm_top.get_legend_handles_labels()
    leg = fig.legend(handles, labels, title="κ", frameon=True,
                     loc="center left", bbox_to_anchor=(0.96, 0.5))

    # make legend background transparent (keep border)
    leg.get_frame().set_facecolor("none")

    fig.tight_layout()
    return fig


def vonmises_gaussian(out: Path) -> Path:
    fig = draw_vonmises_gaussian()
    path = out / "vonmises_gaussian.pdf"
    fig.savefig(path, bbox_inches="tight", transparent=True, metadata=PDF_METADATA)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# tools/paper_figures/von_mises_gaussian_comparison.ipynb, cell 2 (verbatim up to saving)
# ---------------------------------------------------------------------------
def draw_link_functions_and_gradients():
    """The link functions and their gradients in the paper's style;
    returns the figure."""
    mpl.rcdefaults()
    # ---- global style (Arial + consistent mathtext) ----
    plt.rcParams.update({
        "font.family": "Arial",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    })

    mpl.rcParams.update(ARIAL_MATHTEXT_EXTRA)

    PI = np.pi
    EPS = np.finfo(float).eps

    # Define functions and gradients
    def softplus(eta): return np.log1p(np.exp(eta))
    def grad_softplus(eta): return 1 / (1 + np.exp(-eta))
    def rectifier(eta): return np.maximum(EPS, eta)
    def grad_rectifier(eta): return (eta > EPS).astype(float)
    def atan2_fn(eta): return np.arctan2(np.sin(eta), np.cos(eta))
    def grad_atan2_fn(eta):
        grad = np.ones_like(eta)
        wrap_points = np.isclose((eta + PI) % (2 * PI), 0, atol=1e-3)
        grad[wrap_points] = np.nan
        return grad
    def circular_modulo(eta): return ((eta + PI) % (2 * PI)) - PI
    def grad_circular_modulo(eta):
        grad = np.ones_like(eta)
        wrap_points = np.isclose((eta + PI) % (2 * PI), 0, atol=1e-3)
        grad[wrap_points] = np.nan
        return grad
    def identity(eta): return eta
    def grad_identity(eta): return np.ones_like(eta)
    def two_arctan(eta): return 2 * np.arctan(eta)
    def grad_two_arctan(eta): return 2 / (1 + eta**2)
    def exp_fn(eta): return np.exp(eta)
    def grad_exp_fn(eta): return np.exp(eta)

    # --- helper: break lines at discontinuities (prevents vertical wrap lines)
    def plot_with_breaks(ax, x, y, threshold=np.pi, **kwargs):
        y_plot = y.copy()
        jumps = np.where(np.abs(np.diff(y)) > threshold)[0]
        # insert NaN right AFTER the jump so the segment breaks
        y_plot[jumps + 1] = np.nan
        ax.plot(x, y_plot, **kwargs)

    # Plotting range
    eta_range = np.linspace(-10, 10, 1000)

    # Set up subplots
    fig, axes = plt.subplots(4, 3, figsize=(8, 6))
    plt.subplots_adjust(hspace=0.6)

    # ---- transparent figure + axes backgrounds ----
    fig.patch.set_facecolor("none")
    fig.patch.set_alpha(0)
    for ax in axes.ravel():
        ax.set_facecolor("none")
        ax.patch.set_facecolor("none")
        ax.patch.set_alpha(0)

    # Mean direction links
    mean_links = [
        ("2arctan", two_arctan, grad_two_arctan, [-PI - 0.05 * PI, PI + 0.05 * PI], [-0.1, 2.1]),
        # identity: the default mean link (the periodic likelihood wraps mu)
        ("identity (used here)", identity, grad_identity, [-10.5, 10.5], [-0.05, 1.05]),
        # circular modulo: a wrap for reporting; atan2(sin, cos) is the same map
        ("circular mod (wrap)", circular_modulo, grad_circular_modulo, [-PI - 0.05 * PI, PI + 0.05 * PI], [-0.05, 1.05]),
    ]

    # Concentration links
    kappa_links = [
        ("exp", exp_fn, grad_exp_fn, [-1000, np.exp(10)], [-1000, np.exp(10)]),
        ("softplus", softplus, grad_softplus, [-0.5, 10], [-0.05, 1.05]),
        ("rectifier (ε = 0)", rectifier, grad_rectifier, [-0.5, 10], [-0.05, 1.05]),
    ]

    # Panel labels for function plots only
    panel_labels = ["a.", "b.", "c.", "d.", "e.", "f."]

    # Plot mean links
    for i, (name, func, grad, ylims_func, ylims_grad) in enumerate(mean_links):
        ax_f = axes[0, i]
        y = func(eta_range)
        if name.startswith("circular mod"):
            plot_with_breaks(ax_f, eta_range, y, threshold=np.pi, color="tab:red")
        else:
            ax_f.plot(eta_range, y, color="tab:red")
        ax_f.set_title(name)
        ax_f.set_ylabel(r"$\mu(\eta)$")

        # y-axis in radians: ticks from -pi to pi
        if name.startswith("identity"):
            ax_f.set_yticks([-3*PI, -2*PI, -PI, 0, PI, 2*PI, 3*PI])
            ax_f.set_yticklabels([r"$-3\pi$", "", r"$-\pi$", "0", r"$\pi$", "", r"$3\pi$"])
        else:
            ax_f.set_yticks([-PI, -PI/2, 0, PI/2, PI])
            ax_f.set_yticklabels([r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])

        ax_f.set_ylim(ylims_func)
        ax_f.text(-0.12, 1.3, panel_labels[i], transform=ax_f.transAxes,
                  fontsize=12, fontweight="bold", va="top", ha="right")

        ax_g = axes[1, i]
        dy = grad(eta_range)
        ax_g.plot(eta_range, dy, color="tab:red")
        ax_g.set_ylabel(r"$\partial\mu/\partial\eta$")
        ax_g.set_ylim(ylims_grad)

    # Plot kappa links
    for i, (name, func, grad, ylims_func, ylims_grad) in enumerate(kappa_links):
        ax_f = axes[2, i]
        y = func(eta_range)
        ax_f.plot(eta_range, y, color="tab:blue")
        ax_f.set_title(name)
        ax_f.set_ylabel(r"$\kappa(\eta)$")
        ax_f.set_ylim(ylims_func)
        ax_f.text(-0.12, 1.3, panel_labels[i + 3], transform=ax_f.transAxes,
                  fontsize=12, fontweight="bold", va="top", ha="right")

        ax_g = axes[3, i]
        dy = grad(eta_range)
        ax_g.plot(eta_range, dy, color="tab:blue")
        ax_g.set_ylabel(r"$\partial\kappa/\partial\eta$")
        ax_g.set_ylim(ylims_grad)

    # Label bottom x-axes
    for ax in axes[3]:
        ax.set_xlabel(r"$\eta$")

    plt.tight_layout()
    return fig


def link_functions_and_gradients(out: Path) -> Path:
    fig = draw_link_functions_and_gradients()
    path = out / "link-functions-and-gradients.pdf"
    fig.savefig(path, bbox_inches="tight", transparent=True, metadata=PDF_METADATA)
    plt.close(fig)
    return path


def show(draw):
    """Display the figure that ``draw`` (:func:`draw_vonmises_gaussian` or
    :func:`draw_link_functions_and_gradients`) makes, in the paper's style,
    without changing the notebook's matplotlib settings. Returns an
    ``IPython.display.SVG``."""
    import io

    from IPython.display import SVG

    with mpl.rc_context():
        fig = draw()
        buffer = io.StringIO()
        fig.savefig(buffer, format="svg", bbox_inches="tight", facecolor="white")
        plt.close(fig)
    return SVG(buffer.getvalue())


def git_revision() -> dict:
    try:
        rev = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"],
                                      text=True).strip()
        dirty = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain",
                                         "--untracked-files=no"], text=True).strip()
        return {"revision": rev, "dirty": bool(dirty)}
    except (OSError, subprocess.CalledProcessError):
        # a release archive: its recorded commit, and no dirty flag
        from unwrap.pinned import code_revision
        return {"revision": code_revision(REPO), "dirty": None}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--data-root", type=Path, default=None,
                    help="accepted for a uniform interface; these figures read no data")
    ap.add_argument("--font-dir", type=Path, default=None,
                    help="directory with Arial .ttf files")
    ap.add_argument("--only", nargs="+", choices=FIGURES + tuple(NOT_COVERED),
                    default=list(FIGURES))
    a = ap.parse_args(argv)

    missing = [n for n in a.only if n in NOT_COVERED]
    if missing:
        ap.error("; ".join(f"{n}: {NOT_COVERED[n]}" for n in missing))

    fonts = register_arial(a.font_dir)
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)

    draw = {"vonmises_gaussian": vonmises_gaussian,
            "link-functions-and-gradients": link_functions_and_gradients}
    figures = {}
    for name in FIGURES:
        if name not in a.only:
            continue
        pdf = draw[name](out)
        figures[name] = {
            "source": "tools/paper_figures/von_mises_gaussian_comparison.ipynb",
            "inputs": {},
            "output": pdf.name,
            "sha256": sha256(pdf),
        }
        print(f"wrote {pdf}")

    provenance = {
        "script": "notebooks/paper_example_figures.py",
        "code": git_revision(),
        "font_family": "Arial",
        "font_files": {Path(f).name: sha256(Path(f)) for f in fonts},
        "versions": {p: version(p) for p in ("numpy", "scipy", "matplotlib")},
        "python": platform.python_version(),
        "figures": figures,
        "not_covered": NOT_COVERED,
    }
    (out / "paper_example_figures.json").write_text(json.dumps(provenance, indent=1) + "\n")


if __name__ == "__main__":
    main()
