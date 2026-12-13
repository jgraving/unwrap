"""The periwinkle rotation supplement figure, from the pinned fits::

    python notebooks/periwinkle_rotation/figures.py [--download] [--data-root DIR]
        [--output-dir DIR] [--font-dir DIR]

Writes ``periwinkles_multipanel.pdf`` (the circstats supplement figure,
file name as in the paper repository's ``figures/``), a PNG render of it,
and ``periwinkles_multipanel.json``: the numbers quoted with the figure
(convergence gate, residual bias, ELPD differences) and the provenance
(code and data revisions, input and output SHA-256, package versions,
fonts). Nothing is sampled: the six fits are the pinned snapshots of
``fit.py``, checked against their SHA-256, metadata and input data.
"""
from __future__ import annotations

import argparse
import importlib.metadata
import json
import platform
import subprocess
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
NB = HERE.parent
REPO = NB.parent
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))

from unwrap import fit_cache, pinned  # noqa: E402
from unwrap.pinned import sha256  # noqa: E402
from unwrap.plots import resolve_fonts  # noqa: E402

from periwinkle_rotation import data, fit, plots, posthoc  # noqa: E402

STEM = "periwinkles_multipanel"
SOURCES = ("notebooks/periwinkle_rotation/figures.py", "notebooks/periwinkle_rotation/data.py",
           "notebooks/periwinkle_rotation/models.py", "notebooks/periwinkle_rotation/fit.py",
           "notebooks/periwinkle_rotation/posthoc.py", "notebooks/periwinkle_rotation/plots.py",
           "unwrap/circular.py", "unwrap/plots.py", "unwrap/inference.py",
           "unwrap/link/numpy.py", "unwrap/prior.py", "unwrap/fit_cache.py", "unwrap/pinned.py")


def prepare_inputs(root, *, download=False):
    """The pinned data file and the six snapshots under ``root``."""
    pinned.fetch(root, {data.DATA_FILE: data.DATA_SHA256}, data.DATA_REVISION,
                 download=download)
    return pinned.fetch(root, fit.PIN_SHA256, fit.PIN_REVISION, download=download)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-root", type=Path,
                        default=REPO / ".cache" / "periwinkle-figure" / fit.PIN_REVISION,
                        help="unwrap-data checkout (or download cache) holding the pinned files")
    parser.add_argument("--download", action="store_true",
                        help="fetch missing pinned inputs (about 10 MB)")
    parser.add_argument("--output-dir", type=Path, default=plots.FIG_DIR)
    parser.add_argument("--font-dir", type=Path,
                        help="directory with licensed Arial regular/bold .ttf files")
    args = parser.parse_args(argv)

    if fit_cache.enabled():
        raise SystemExit("UNWRAP_PY_FIT_CACHE is set: the figure reads only the pinned fits")
    fonts = resolve_fonts(args.font_dir)
    root = prepare_inputs(args.data_root, download=args.download)
    df = data.load_periwinkle_table(data_root=root)
    fits = fit.load_all(df, root=root, verbose=False)
    gate = posthoc.convergence_gate(fits)
    posthoc.check_gate(gate)
    for frame, by_model in fits.items():
        for name, (_, idata) in by_model.items():
            posthoc.check_mean_direction(frame, name, idata, df)

    mpl.rcParams.update({**plots.RC, "font.family": "Arial", "pdf.fonttype": 42,
                         "svg.fonttype": "none"})
    fig = plots.multipanel(fits, df, gate)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    pdf, png = out / f"{STEM}.pdf", out / f"{STEM}.png"
    fig.savefig(pdf, bbox_inches="tight", transparent=True,
                metadata={"CreationDate": None, "Creator": "unwrap periwinkle_rotation/figures.py"})
    fig.savefig(png, bbox_inches="tight", dpi=200, facecolor="white",
                metadata={"Software": None})
    plt.close(fig)

    try:
        code_revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO,
                                                text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        code_revision = None
    record = {
        "figure": f"{STEM}.pdf",
        "numbers": posthoc.summary(fits, df, gate),
        "data_repository": pinned.DATA_REPO,
        "data_revision": data.DATA_REVISION, "fit_revision": fit.PIN_REVISION,
        "inputs_sha256": {data.DATA_FILE: data.DATA_SHA256, **fit.PIN_SHA256},
        "code_revision": code_revision,
        "source_sha256": {rel: sha256(REPO / rel) for rel in SOURCES},
        "python": platform.python_version(),
        "packages": {n: importlib.metadata.version(n) for n in
                     ("numpy", "scipy", "pandas", "matplotlib", "arviz", "xarray", "bambi", "pymc")},
        "font_family": "Arial", "fonts": fonts,
        "outputs_sha256": {p.name: sha256(p) for p in (pdf, png)},
    }
    (out / f"{STEM}.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"Wrote {pdf}, {png.name} and {STEM}.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
