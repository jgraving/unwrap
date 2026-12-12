"""Supplementary locust direction-mixture figures from the pinned fits.

Redraws three figures of the circstats paper's supplement from the
``locust_direction_mixture_model`` notebook, calling the notebook's own
plotting functions (``locust_direction_plots``) with the notebook's
arguments:

* ``locust_directional_individual_ppc.pdf``          (cell 24, ``plot_individual_ppc_grid``)
* ``locust_elpd_by_individual_ab.pdf``                (cell 18, ``plot_elpd_by_individual``)
* ``locust_directional_hypothesis_individual_ab.pdf`` (cell 34, ``plot_hypothesis_individual``)

Nothing is sampled or refit. The bimodal and unimodal posteriors are read
from the ``fit_cache/`` of an ``unwrap-data`` checkout at the pinned revision
(``$UNWRAP_DATA_ROOT/unwrap-data``), and the trajectories from its
``directional/``. Every input file is checked against the SHA-256 below
before it is read; a missing file or a mismatch stops the run.

The ELPD figure needs the per-observation log-likelihood, which the stored
fits do not carry. As in the notebook (cells 11 and 15) and in
``locust_circ_stats_figure.py``, it is computed with
``pm.compute_log_likelihood`` on the rebuilt *PyMC* model graphs (no Bambi
model is involved, so the centring/offset pitfall in AGENTS.md does not
apply: the stored posterior holds exactly the model's free variables).
This is a deterministic evaluation of the stored draws, not sampling.

Output (``--output-dir``): the PDFs under the paper's file names and
``locust_direction_supplement_figures.json`` (inputs and their hashes, code
revision, package versions, fonts, output hashes). Runs are byte-for-byte
reproducible: fixed seeds (``locust_posthoc``) and no PDF creation date.

Usage::

    UNWRAP_DATA_ROOT=<dir holding the unwrap-data checkout> MPLBACKEND=Agg \\
        python notebooks/locust_direction_supplement_figures.py \\
        --output-dir OUT --font-dir FONTS [--only NAME[,NAME...]]
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import pathlib
import platform
import shutil
import subprocess
import sys

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))

STEM = "locust_direction_supplement_figures"

#: unwrap-data revision the fits and trajectories come from (the driver's
#: LOCUST_DIRECTION_PIN in tools/reproduce_paper.py).
DATA_REVISION = "93d80967f2f9f2ec030bc8e480fb0c7b075e154d"

#: Every file this script reads from the unwrap-data checkout.
INPUT_SHA256 = {
    "fit_cache/locust_direction_bimodal.nc": "602c2d12dca71836177f21bfa4c61ff226a6db6531b0405b20af0de10ca0452c",
    "fit_cache/locust_direction_bimodal.meta.json": "1f6fd5d269169bbfba9d1318e190679866940f10a4b52cbb2547affbdc865719",
    "fit_cache/locust_direction_unimodal.nc": "62c681aa3ac250a5a282afd224004d31b1d2ca8930edc5deb4ade48f29d33b4d",
    "fit_cache/locust_direction_unimodal.meta.json": "1f2e8ea90f2206541424b1fa0734f121881772297f28255a0c1ba254a3a788b7",
    "directional/XY_raw_50cm__20230826_1021.parquet": "22c937bd7fefe5261fd4f91935ec982c2cde6e6a4dfcd6fe526683255a93ba0b",
    "directional/XY_raw_50cm__20230826_1051.parquet": "a87da7354b721691ab99a173f3bceb93167ca713531f5e5189837a8d1a541d15",
    "directional/XY_raw_50cm__20230826_1121.parquet": "20ac8fc5c816c90b50299efec08c142da039b6bac5f972c07a9964fb37cde6e1",
    "directional/XY_raw_50cm__20230826_1152.parquet": "1fa5b7f2a89f2e88c6e3c6c0b7a79666dc0c8159660da062799a388e38d0272d",
    "directional/XY_raw_50cm__20230826_1225.parquet": "8f28d7920e0900a1d1b308c76054799167016032d1d707d3fba8e3441449221b",
    "directional/XY_raw_50cm__20230826_1254.parquet": "a7ee98869a1e152fbf8a3487d8fc1d8db77084a831a6ae676f6d77969f0a0946",
    "directional/XY_raw_50cm__20230826_1324.parquet": "b053421a90c872a69dcb6fa4eeebe499bfe74ef948635efb4296b352c43bbfe8",
    "directional/XY_raw_50cm__20230826_1358.parquet": "5180f86ccf9f79fcb40cea44227482d39f041f05ecee6d60d24bc19d81758b4d",
    "directional/XY_raw_50cm__20230826_1431.parquet": "5a09b8b9f8d0eb8e41b806b4740f08d729ff9cc3b51f2eb0323b6659a70fab17",
    "directional/XY_raw_50cm__20230826_1501.parquet": "7dad1fd8dd62f11dc9ed34d7e6f399816f59d02376993acd96e16ba04925d5f3",
    "directional/XY_raw_50cm__20230826_1531.parquet": "b9cc3db7a73020ff9d5646c053930fb9350f6f36bdc487be216cfb4183f4ba1b",
    "directional/XY_raw_50cm__20230826_1604.parquet": "59df91f181d61eb565f555d2026bd526f1ef126c6ca352c19bbadedd5c439e25",
    "directional/XY_raw_50cm__20230826_1635.parquet": "248f9c840269b3f440d67af270d4dd947c051016713a38177c28542f2b87df42",
    "directional/XY_raw_50cm__20230826_1709.parquet": "55d1de0df58dcb4a185143e6ecd2e2265559a7a78f116934d1452d6fd661ebaf",
    "directional/XY_raw_50cm__20240119_1200.parquet": "ee2f928eda3632753462c9041d0258c3aebfeb96b53eaa102763579f7d28a593",
    "directional/XY_raw_50cm__20240119_1243.parquet": "e8211dd6fb55050c5ea4d9b69cfc8f3a85fa98390cf2991b09feba39df9f4cd2",
    "directional/XY_raw_50cm__20240119_1316.parquet": "46ae04c3ed3edd731c6cbb957ca40881892a2fef029be4ff170cb05facd6c03b",
    "directional/XY_raw_50cm__20240119_1346.parquet": "4e0490f880a9cf437141f7ac5fe5b78d4fbf6136bc652b3dc3263e02fd9dfafc",
    "directional/XY_raw_50cm__20240119_1415.parquet": "5862f16e3e569a7935fbd41254218a6af8abdc60eee0756814f401be0d45aaaa",
    "directional/XY_raw_50cm__20240119_1449.parquet": "36c66662b303f9a7320e02f0606f9313106b44e100b72983c2c8191e3a4880a1",
    "directional/XY_raw_50cm__20240119_1521.parquet": "329096ae50e84ba0bac100cbd61de68bb7e5abb655f5b403ee19c24f6b75055f",
    "directional/XY_raw_50cm__20240119_1632.parquet": "881a0342bb77f3d71da5adbb0ceadefb096153e6e7d0ad3dbc677f68d532eb41",
    "directional/XY_raw_50cm__20240122_1311.parquet": "367cf45a7e95c503710807a00d9e37f5b06aa8b50f7cee7607a87c4455796762",
    "directional/XY_raw_50cm__20240122_1342.parquet": "8e2364ea2b9895de90c91a3b22e7170c3844a3ba9669fbe65bbcf77106a1442a",
    "directional/XY_raw_50cm__20240122_1411.parquet": "6c936dab593f26a9882e9f790e2e241f0fb2d133b98a22f4f4c80b54efe309f6",
    "directional/XY_raw_50cm__20240122_1444.parquet": "c6a8e93b06fa6cd3e151070053891064fe3a800ded99e6c2fc341100fe43b923",
    "directional/XY_raw_50cm__20240122_1515.parquet": "d59d89abb59d22c026889f05319434d77954dbdd3bddf6911cb09738dd203c84",
    "directional/XY_raw_50cm__20240122_1556.parquet": "e7e87d5141bd2d57bba580274919965c1ffffa2351fa4f28b49c79db39917c21",
    "directional/XY_raw_50cm__20240122_1626.parquet": "1414e93c2646572dc8e88d8aa4e74bb5c48a97b51f385a19650b0643a608385c",
    "directional/XY_raw_50cm__20240122_1701.parquet": "7c6b914142293ef53839e73f91c5f4862a95cd0c1c42c80ce9be2355ec7496b9",
    "directional/XY_raw_50cm__20240122_1742.parquet": "de733677566c1e9225baeda07242b649cdb6f8b866193698b5a785a3ea51d4b4",
    "directional/XY_raw_50cm__20240122_1815.parquet": "cca13da935480f32fd8665b868ffa63c0d1b89c4168e06e92c5e1a432464e11b",
    "directional/XY_raw_8cm__20240126_1923.parquet": "ba0706ba10598301ad9b29fe66a116cc1a51b1cdbbd0574095e20c61d0999d40",
    "directional/XY_raw_8cm__20240126_1947.parquet": "be6aebf3fc9232a54d3cc8838d5a0a36c61b75b0379f87aaa86573bf398b8528",
    "directional/XY_raw_8cm__20240126_2024.parquet": "40c8f1e492667bfa871c128430d410876bd93d193a8370ea7756d9a30f2e1f31",
    "directional/XY_raw_8cm__20240126_2054.parquet": "bd6519d08c5fc2ce8bf0a0db51a0a6c37c29acf6c58626ed623f43fbc48f8189",
    "directional/XY_raw_8cm__20240127_1354.parquet": "a45d63690292a23ed63352cc7726d518186507f5389bd77910d651e372e24877",
    "directional/XY_raw_8cm__20240127_1416.parquet": "04e876ca9abfe14ec177aad7e4092d9dbd71f9bc75c8504ceda1e3f3d0d5b133",
    "directional/XY_raw_8cm__20240127_1502.parquet": "8e68b02dbfc0dd595971516673ae78a434a0e4a32577d619d7c5efbcdfa02322",
    "directional/XY_raw_8cm__20240127_1525.parquet": "3665ea7f48ab987c5e9150f4c71baa06ccc4cc58f920c14da063fa80e3826909",
    "directional/XY_raw_8cm__20240127_1600.parquet": "3da2ad9558f911e870860767cc5f8d948c6704982884e21b6f319906a773e96c",
    "directional/XY_raw_8cm__20240127_1623.parquet": "a6858f8f1536ffc323d4551869e303b6c1b3976a215f6fcf56d5893ea4c5ca45",
    "directional/XY_raw_8cm__20240127_1648.parquet": "7300ed849369b91b573eda8b82179cc06f75eee72a109c3decdc4c7179d30434",
    "directional/XY_raw_8cm__20240127_1712.parquet": "063acd2a92720885cf2666fa6d172165779d3a65fa443e99579a0a0ac16c51d8",
    "directional/XY_raw_8cm__20240127_1733.parquet": "a520685af6b75d7379b30aa17208461e99773f4264cb854827a9964f5874eaf7",
    "directional/XY_raw_8cm__20240127_1735.parquet": "ba7c1733704d5b29867b7f22bfb7a234532f44b6390b0f4755c8b953b1289af5",
    "directional/XY_raw_8cm__20240127_1741.parquet": "b2a97b9d9167f8a2ec2d313486782ce012d90273990609b6898be97940b0178b",
    "directional/XY_raw_8cm__20240328_0941.parquet": "e2d06efec2fb08e792dfc7bf5794fe53573b921967cef123149eb080476e58fe",
    "directional/XY_raw_8cm__20240328_1002.parquet": "2d93ded8bc6a4ac19f69249974281d26551eba41fe1ac66d384b204bcfa0ee67",
    "directional/XY_raw_8cm__20240328_1032.parquet": "ab76309d21f55b83ea36c3de08050dde16dfec647d1eb4f86696334a321b3f95",
    "directional/XY_raw_8cm__20240328_1104.parquet": "407301f070d126de7afc9a46a11259a99fcd4aba26069765240f02e2c72fc36f",
    "directional/XY_raw_8cm__20240328_1137.parquet": "1e7085a23a959d7a7e58f6bc53b774598aa1ff04e2e6a3dbebdc80b4ace415a6",
    "directional/XY_raw_8cm__20240328_1213.parquet": "1f8d24367b755eb34103054a1d619c9d7832db2c8ea7f75965c3347f8af712a3",
    "directional/XY_raw_8cm__20240328_1242.parquet": "0bd5c48424a9d7cf71f9f721df150b3b883c2b6116d6750c6c64ff493203cad9",
}

#: Paper file name -> (notebook cell, plotting function, fits it needs).
FIGURES = {
    "locust_directional_individual_ppc.pdf":
        (24, "plot_individual_ppc_grid", ("bimodal",)),
    "locust_elpd_by_individual_ab.pdf":
        (18, "plot_elpd_by_individual", ("bimodal", "unimodal")),
    "locust_directional_hypothesis_individual_ab.pdf":
        (34, "plot_hypothesis_individual", ("bimodal",)),
}

#: Worker processes for the per-individual bootstrap KDE (each individual
#: has its own seed, so the result does not depend on this; it only bounds
#: memory on a shared machine).
KDE_WORKERS = 4

FONT_FAMILY = "Arial"
CREATOR = "unwrap notebooks/locust_direction_supplement_figures.py"


class InputError(RuntimeError):
    """A pinned input is missing or does not match its hash."""


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def data_checkout() -> pathlib.Path:
    root = os.environ.get("UNWRAP_DATA_ROOT")
    if not root:
        raise InputError("UNWRAP_DATA_ROOT is not set (the directory holding the "
                         f"unwrap-data checkout at {DATA_REVISION})")
    checkout = pathlib.Path(root).resolve() / "unwrap-data"
    if not checkout.is_dir():
        raise InputError(f"no unwrap-data checkout at {checkout}")
    return checkout


def verify_inputs(checkout: pathlib.Path) -> None:
    """Hash every pinned input; also refuse unpinned files in directional/
    (``load_directional`` reads every parquet file there)."""
    problems = []
    for rel, expected in INPUT_SHA256.items():
        path = checkout / rel
        if not path.is_file():
            problems.append(f"missing {path}")
        elif sha256(path) != expected:
            problems.append(f"checksum mismatch {path}")
    pinned = {rel for rel in INPUT_SHA256 if rel.startswith("directional/")}
    present = {f"directional/{p.name}" for p in (checkout / "directional").glob("*.parquet")}
    problems += [f"unpinned input {checkout / rel}" for rel in sorted(present - pinned)]
    if problems:
        raise InputError("pinned inputs failed:\n  " + "\n  ".join(problems))


def setup_fonts(font_dir):
    if font_dir:
        files = sorted(pathlib.Path(font_dir).glob("*.[tT][tT][fF]"))
        if not files:
            raise SystemExit(f"no .ttf files in --font-dir {font_dir}")
        for f in files:
            font_manager.fontManager.addfont(str(f))
    resolved = {}
    for weight, style in (("normal", "normal"), ("bold", "normal"), ("normal", "italic")):
        try:
            path = font_manager.findfont(
                font_manager.FontProperties(family=FONT_FAMILY, weight=weight, style=style),
                fallback_to_default=False)
        except ValueError as exc:
            raise SystemExit(f"{FONT_FAMILY} {weight}/{style} is not installed "
                             "(see AGENTS.md); not rendering with a fallback") from exc
        resolved[f"{weight}/{style}"] = pathlib.Path(path).name
    return resolved


def apply_style(plots):
    """The notebook's style (``plots.set_style()``), plus mathtext set in
    Arial: the ELPD figure's x label holds ``$-$``, which the default
    mathtext fontset would draw in DejaVu Sans."""
    plots.set_style()
    mpl.rcParams.update({
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT_FAMILY,
        "mathtext.sf": FONT_FAMILY,
        "mathtext.it": f"{FONT_FAMILY}:italic",
        "mathtext.bf": f"{FONT_FAMILY}:bold",
        "mathtext.cal": FONT_FAMILY,
        "mathtext.tt": FONT_FAMILY,
        "mathtext.fallback": None,
    })


def load_data(checkout):
    import pandas as pd
    from unwrap.datasets import load_directional
    from unwrap.preprocess import rediscretize_parallel

    raw = load_directional(data_root=checkout)
    df = rediscretize_parallel(raw)
    # notebook cell 3: dense animal ids (two recordings yield no steps)
    df["animal_id"] = pd.factorize(df["animal_id"], sort=True)[0]
    return df


def load_fits(checkout, df, need):
    """Read the stored posteriors (hash-checked above) and, for the ELPD
    figure, attach the pointwise log-likelihood (notebook cells 11/15)."""
    import arviz as az
    import pymc as pm
    from locust_circ_stats_figure import build_models

    fits = {}
    for name in need:
        idata = az.from_netcdf(checkout / "fit_cache" / f"locust_direction_{name}.nc")
        fits[name] = idata.load() if hasattr(idata, "load") else idata
    if "unimodal" in need:  # only the ELPD figure needs the log-likelihood
        models = dict(zip(("bimodal", "unimodal"), build_models(df)))
        for name in need:
            with models[name]:
                fits[name] = pm.compute_log_likelihood(fits[name], progressbar=False)
    return fits


def check_pdf_fonts(path):
    """Font names in ``path`` from pdffonts; fail on any non-Arial face."""
    exe = shutil.which("pdffonts")
    if exe is None:
        return None
    out = subprocess.run([exe, str(path)], check=True, capture_output=True,
                         text=True).stdout.splitlines()[2:]
    names = sorted({line.split()[0].split("+")[-1] for line in out if line.strip()})
    bad = [n for n in names if not n.startswith("Arial")]
    if bad:
        raise RuntimeError(f"{path}: non-Arial fonts {bad}")
    return names


def git_revision():
    try:
        rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO,
                                      text=True, stderr=subprocess.DEVNULL).strip()
        dirty = subprocess.check_output(
            ["git", "status", "--porcelain", "--untracked-files=no", "--", "notebooks", "unwrap"],
            cwd=REPO, text=True, stderr=subprocess.DEVNULL).strip()
        return rev, bool(dirty)
    except (OSError, subprocess.CalledProcessError):
        return None, None


def render(name, fits, df, plots, out_dir):
    cell, func, _ = FIGURES[name]
    plt.close("all")
    fn = getattr(plots, func)
    if func == "plot_individual_ppc_grid":
        fn(fits["bimodal"], df, save=False)
    elif func == "plot_elpd_by_individual":
        fn({"Bimodal": fits["bimodal"], "Unimodal": fits["unimodal"]}, df, save=False)
    elif func == "plot_hypothesis_individual":
        fn(fits["bimodal"], save=False)
    fig = plt.gcf()
    path = out_dir / name
    # same arguments as unwrap.plots.save_figure (the notebook's saver),
    # without the creation date so reruns are byte-identical
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01,
                transparent=False,
                metadata={"Creator": CREATOR, "CreationDate": None})
    plt.close(fig)
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=pathlib.Path, required=True)
    parser.add_argument("--font-dir", default=None,
                        help="directory of Arial .ttf files to register")
    parser.add_argument("--only", default=None,
                        help="comma-separated subset of: " + ", ".join(FIGURES))
    args = parser.parse_args(argv)

    names = list(FIGURES)
    if args.only:
        names = [n.strip() for n in args.only.split(",") if n.strip()]
        names = [n if n.endswith(".pdf") else n + ".pdf" for n in names]
        unknown = [n for n in names if n not in FIGURES]
        if unknown:
            parser.error(f"unknown figure(s) {unknown}; choose from {list(FIGURES)}")

    fonts = setup_fonts(args.font_dir)
    checkout = data_checkout()
    verify_inputs(checkout)

    import locust_posthoc as posthoc
    import locust_direction_plots as plots
    posthoc.N_JOBS = min(posthoc.N_JOBS, KDE_WORKERS)
    apply_style(plots)

    df = load_data(checkout)
    need = sorted({fit for n in names for fit in FIGURES[n][2]})
    fits = load_fits(checkout, df, need)

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for name in names:
        path = render(name, fits, df, plots, out_dir)
        outputs[name] = {"sha256": sha256(path),
                         "notebook_cell": FIGURES[name][0],
                         "function": f"locust_direction_plots.{FIGURES[name][1]}",
                         "fits": [f"locust_direction_{f}" for f in FIGURES[name][2]],
                         "pdf_fonts": check_pdf_fonts(path)}
        print(f"saved {path}", flush=True)

    revision, dirty = git_revision()
    packages = ("numpy", "scipy", "pandas", "matplotlib", "arviz", "pymc",
                "pytensor", "xarray", "joblib")
    info = {
        "script": "notebooks/locust_direction_supplement_figures.py",
        "notebook": "notebooks/locust_direction_mixture_model.ipynb",
        "code_revision": revision,
        "code_dirty": dirty,
        "data_repository": "jgraving/unwrap-data",
        "data_revision": DATA_REVISION,
        "inputs_sha256": INPUT_SHA256,
        "n_observations": int(len(df)),
        "n_individuals": int(df["animal_id"].nunique()),
        "log_likelihood": ("pm.compute_log_likelihood on the rebuilt PyMC graphs "
                           "(notebook cells 10/14, locust_circ_stats_figure.build_models) "
                           "for the ELPD figure; no sampling or refitting"),
        "seeds": {"individual_kde_base_seed": posthoc.BASE_SEED,
                  "individual_kde_bootstraps": posthoc.N_BOOT_KDE},
        "style_changes_vs_notebook": [
            "mathtext set to Arial (custom fontset) so '$-$' in the ELPD "
            "figure's x label is not drawn in DejaVu Sans",
            "PDF written without CreationDate and with Creator set to this script",
        ],
        "font_family": FONT_FAMILY,
        "fonts": fonts,
        "python": platform.python_version(),
        "packages": {p: importlib.metadata.version(p) for p in packages},
        "outputs": outputs,
    }
    (out_dir / f"{STEM}.json").write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
    print(f"saved {out_dir / (STEM + '.json')}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except InputError as exc:
        raise SystemExit(f"error: {exc}")
