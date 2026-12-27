"""Per-bat posterior predictive check of the vMU fit, in the paper's style.

Supplement to the bat homing composite. For each of the 67 bats, the kernel density of
the observed bearings beside those of bearings simulated from the bat's own fitted
mixture (``ppc.individual_ppc``). The bat notebook shows the same figure.

    python notebooks/bat_homing/individual_ppc.py --data-root PATH \
        --font-dir /path/to/arial-fonts
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import arviz as az
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from bat_homing import figure_core as core, plots, ppc  # noqa: E402

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "assets" / "goldshtein-bats-individual-ppc"
STEM = "bat_individual_ppc"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=core.ROOT / ".cache/goldshtein-bats-figure" / core.pinned.FITS_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)
    root = core.prepare_inputs(args.data_root, download=args.download)
    fonts = core.resolve_fonts(args.font_dir, args.font_family)
    _, df_track, _ = core.model_table(root, "harmonic")
    fit = f"fit_cache/{core.FIELD_FITS['harmonic']['vmu']}.nc"
    check = ppc.individual_ppc(az.from_netcdf(root / fit), df_track)
    style = {"font.family": args.font_family, "font.size": 7, "pdf.fonttype": 42,
             "text.color": "#222222"}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(style):
        fig = plots.plot_individual_ppc(check, save=False)
        pdf = args.output_dir / f"{STEM}.pdf"
        fig.savefig(pdf, metadata={"Title": "bat individual ppc",
                                   "CreationDate": None, "ModDate": None})
        fig.savefig(args.output_dir / f"{STEM}.png", dpi=200)
        plt.close(fig)
    individuals = check["individuals"]
    summary = {
        "inputs_sha256": core.INPUT_HASHES,
        "data_revision": core.DATA_REVISION,
        "fonts": fonts,
        "fit": fit,
        "interval": {"kind": "pointwise highest-density interval",
                     "probability": ppc.HDI_PROB},
        "kde_kappa": ppc.KAPPA_KDE_INDIVIDUAL,
        "posterior_draws_per_bat": ppc.N_DRAWS,
        "seed": ppc.SEED,
        "share_of_angles_inside": {str(c["tag"]): c["inside"] for c in individuals},
        "mean_share_of_angles_inside": sum(c["inside"] for c in individuals) / len(individuals),
    }
    (args.output_dir / f"{STEM}.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"mean share of angles inside: {summary['mean_share_of_angles_inside']:.3f}")


if __name__ == "__main__":
    main()
