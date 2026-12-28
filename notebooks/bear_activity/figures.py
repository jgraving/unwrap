"""The paper's figure of black bear activity, ``black_bear_activity.pdf``.

The model of ``bear_activity.ipynb`` is rebuilt from the pinned occasion
table, and the posterior is the stored fit
``fit_cache/periodic_black_bear_fit.nc`` from ``jgraving/unwrap-fits`` (both
checked against SHA-256, and the table against the rows the fit was sampled
on). The curves are posterior medians and HDIs, so no random draws are taken.
The figure is drawn by the notebook's own function
(``plots.plot_black_bear_activity``). The PDF is written without a creation
date, so reruns are byte-identical.

Usage::

    python notebooks/bear_activity/figures.py --output-dir OUT \
        --data-root DIR --font-dir /path/to/arial

``--data-root`` is a directory holding the pinned files under their
repository paths (``fit_cache/`` and ``black_bears/``), such as the one
``tools/reproduce_paper.py`` prepares. ``black_bear_activity.json`` records
the inputs, fonts and package versions.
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

NOTEBOOKS = Path(__file__).resolve().parents[1]
REPO = NOTEBOOKS.parent
if str(NOTEBOOKS) not in sys.path:
    sys.path.insert(0, str(NOTEBOOKS))

import bambi as bmb  # noqa: E402

from bear_activity import data, plots  # noqa: E402
from unwrap import cache, pinned  # noqa: E402
from unwrap.plots import resolve_fonts  # noqa: E402
from unwrap.plots.export import save_pdf  # noqa: E402

FIGURE_NAME = "black_bear_activity"

#: The black bear fit of bear_activity.ipynb, published in
#: jgraving/unwrap-fits after the fits moved there (jgraving/unwrap#467),
#: and the occasion table it was fit to, from unwrap-data.
BEAR_FITS_REPO = "jgraving/unwrap-fits"
BEAR_FITS_REVISION = "09e686cf130356d34f2d95b5b2e31eaa21b964c4"
BEAR_FIT_SHA256 = {
    "fit_cache/periodic_black_bear_fit.nc":
        "2ef11d6e49d419657e69b45834d967c662eac09581ab0b59beee666b2c594aca",
    "fit_cache/periodic_black_bear_fit.meta.json":
        "9ec32eaaee09d797698e9c8a60aa66bb6c38ae6961ece3f8778e8e00cdb120d8",
    "fit_cache/periodic_black_bear_fit.rows.json.gz":
        "55b7053f0d4f5880aa6adc1fa8ef7dab1e6cfb299936f3c8c6b180827f584502",
}
BEAR_DATA_REVISION = "e803ab6f44a3a722b852ea62d21bf8bcc7812c0c"
BEAR_DATA_SHA256 = {
    "black_bears/occasions_cbind_Ursus_americanus_seasons.csv":
        "92fbf587583e29871734cfdf37ddec9b47a4a499d78197d84dab63f5fdd5a8e5",
}
#: The notebook's bear fit settings (``SEED``, ``BEAR_TUNE``, ``BEAR_DRAWS``).
BEAR_META = {"model": "periodic_black_bear", "seed": 42, "tune": 1000, "draws": 1000}

PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None,
                "Producer": None}


def black_bear_activity(path: Path, data_root: Path) -> dict:
    """The notebook's black bear model and figure cells, on the stored fit."""
    data_root = Path(data_root).resolve()
    inputs = {f"{source}:{rel}": digest
              for source, hashes in ((f"{BEAR_FITS_REPO}@{BEAR_FITS_REVISION}", BEAR_FIT_SHA256),
                                     (f"jgraving/unwrap-data@{BEAR_DATA_REVISION}",
                                      BEAR_DATA_SHA256))
              for rel, digest in pinned.check_files(data_root, hashes, source).items()}

    mpl.rcdefaults()
    plots.set_style()

    # Cells "Read the authors' occasion table" and the model cell, verbatim.
    bears = data.load_black_bear_occasions(data_root)
    bear_priors = {
        "Intercept": bmb.Prior("Normal", mu=-6, sigma=2),
        "common": bmb.Prior("Normal", mu=0, sigma=1),
        "1|Site": bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1)),
    }
    bear_model = bmb.Model(
        "p(success, trials) ~ (cos24 + sin24 + cos12 + sin12) * Season + (1|Site)",
        bears,
        family="binomial",
        priors=bear_priors,
    )

    # The stored fit, checked against the table it was sampled on.
    table = bears[["Site", "Time", "Season", "success", "trials"]].astype({"Season": str})
    fits = data_root / "fit_cache"
    meta = json.loads((fits / "periodic_black_bear_fit.meta.json").read_text())
    cache.check_data(table, meta["data_sha256"],
                     rows_path=fits / "periodic_black_bear_fit.rows.json.gz",
                     label="black bear occasions")
    trace = cache.load_snapshot("periodic_black_bear_fit", expect=BEAR_META,
                                directory=fits)
    bear_model.build()

    # Cell "bear_curves = ..." (posterior median and HDI; no random draws).
    curves = plots.black_bear_activity(bear_model, trace)
    fig = plots.plot_black_bear_activity(curves, save=False)
    save_pdf(fig, path, PDF_METADATA)
    plt.close(fig)
    return {"source": "notebooks/bear_activity/bear_activity.ipynb via "
                      "bear_activity.plots.plot_black_bear_activity",
            "fit_meta": BEAR_META, "inputs": inputs}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True,
                        help="directory holding the pinned fit_cache/ and black_bears/ files")
    parser.add_argument("--font-dir", type=Path, default=None,
                        help="directory with Arial .ttf files")
    args = parser.parse_args(argv)

    fonts = resolve_fonts(args.font_dir, italic=True)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    pdf = out / f"{FIGURE_NAME}.pdf"
    provenance = {
        "script": "notebooks/bear_activity/figures.py",
        "code": {"revision": pinned.code_revision(REPO),
                 "dirty": pinned.code_changed(REPO, untracked=False)},
        "font_family": "Arial",
        "font_files": {f["file"]: f["sha256"] for f in fonts.values()},
        "versions": {p: version(p) for p in ("numpy", "matplotlib", "pymc", "pytensor",
                                             "arviz", "xarray", "bambi",
                                             "unwrap-circular")},
        "python": platform.python_version(),
        **black_bear_activity(pdf, args.data_root),
        "output": pdf.name,
        "sha256": pinned.sha256(pdf),
    }
    (out / f"{FIGURE_NAME}.json").write_text(json.dumps(provenance, indent=1) + "\n")
    print(f"wrote {pdf}")


if __name__ == "__main__":
    main()
