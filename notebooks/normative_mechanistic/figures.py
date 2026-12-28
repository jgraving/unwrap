"""The paper's figure of the von Mises steering policy, ``vonmises_navigation.pdf``.

It is drawn by the notebook's own function (``plots.plot_navigation``) from
exact densities and seeded paths. No model is fitted. Differences from the
notebook:

* "Target g" and "Start x" are labelled on the kappa = 0.5 paths, and there is
  no goal triangle above the density curves
  (``label_column=1, top_target=False``);
* the PDF is written without a creation date, so reruns are byte-identical.

Usage::

    python notebooks/normative_mechanistic/figures.py --output-dir OUT \
        --font-dir /path/to/arial

``vonmises_navigation.json`` records the seeds, fonts and package versions.
"""
from __future__ import annotations

import argparse
import json
import platform
import sys
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

NOTEBOOKS = Path(__file__).resolve().parents[1]
REPO = NOTEBOOKS.parent
if str(NOTEBOOKS) not in sys.path:
    sys.path.insert(0, str(NOTEBOOKS))

from normative_mechanistic import models, plots  # noqa: E402
from unwrap import pinned  # noqa: E402
from unwrap.plots import ARIAL_MATHTEXT, resolve_fonts  # noqa: E402
from unwrap.plots.export import save_pdf  # noqa: E402

FIGURE_NAME = "vonmises_navigation"
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None,
                "Producer": None}


def vonmises_navigation(path: Path) -> dict:
    """Save the figure as a PDF and return its source and seeds."""
    mpl.rcdefaults()
    plots.set_style()
    mpl.rcParams.update(ARIAL_MATHTEXT)

    # The simulation of the notebook.
    start = np.array([0, 0], dtype=np.float32)
    target = np.array([0, 10], dtype=np.float32)
    kappas, seed = [0, 0.5, 2, 5], 12345
    angles, outlines = models.policy_outlines(kappas, models.goal_direction(start, target))
    paths = [models.simulate_paths(kappa, seed + i, start, target)
             for i, kappa in enumerate(kappas)]

    fig = plots.plot_navigation(start, target, kappas, angles, outlines, paths,
                                label_column=1, top_target=False, save=False)
    save_pdf(fig, path, PDF_METADATA)
    plt.close(fig)
    return {"source": "notebooks/normative_mechanistic/normative_mechanistic.ipynb via "
                      "normative_mechanistic.plots.plot_navigation",
            "seeds": {"trajectories": [seed + i for i in range(len(kappas))]}}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--font-dir", type=Path, default=None,
                        help="directory with Arial .ttf files")
    args = parser.parse_args(argv)

    fonts = resolve_fonts(args.font_dir, italic=True)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    pdf = out / f"{FIGURE_NAME}.pdf"
    provenance = {
        "script": "notebooks/normative_mechanistic/figures.py",
        "code": {"revision": pinned.code_revision(REPO),
                 "dirty": pinned.code_changed(REPO, untracked=False)},
        "font_family": "Arial",
        "font_files": {f["file"]: f["sha256"] for f in fonts.values()},
        "versions": {p: version(p) for p in ("numpy", "matplotlib", "unwrap-circular")},
        "python": platform.python_version(),
        **vonmises_navigation(pdf),
        "output": pdf.name,
        "sha256": pinned.sha256(pdf),
    }
    (out / f"{FIGURE_NAME}.json").write_text(json.dumps(provenance, indent=1) + "\n")
    print(f"wrote {pdf}")


if __name__ == "__main__":
    main()
