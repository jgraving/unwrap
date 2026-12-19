"""Three paper figures drawn from the model notebooks, without the notebooks.

* ``vonmises_navigation.pdf``: the von Mises steering policy figure of
  ``normative_mechanistic.ipynb`` (exact densities plus seeded Monte-Carlo
  trajectories; no model fit is involved).
* ``periodic_beta_fit.pdf``: the periodic Beta fit that
  ``periodic_not_circular.ipynb`` used to open with (the notebook now
  covers only the black bear data, so this script is the figure's only
  source; the cells it reproduces are copied below). The simulated data are regenerated with
  the notebook's seed, the posterior is read from the stored fit
  ``fit_cache/periodic_not_circular_fit.nc`` in a pinned ``jgraving/unwrap-data``
  checkout (checked against SHA-256), and the posterior predictive draws are
  taken from that stored posterior with a fixed seed. Nothing is sampled
  from the model's posterior or refit.
* ``black_bear_activity.pdf``: the black bear figure of
  ``periodic_not_circular.ipynb``. The model is rebuilt from the pinned
  occasion table, and the posterior is the stored fit
  ``fit_cache/periodic_black_bear_fit.nc`` from ``jgraving/unwrap-fits``
  (both checked against SHA-256, and the table against the rows the fit
  was sampled on). The curves are posterior medians and HDIs, so no random
  draws are taken.

The figures are drawn by the notebooks' own helpers
(``normative_mechanistic_plots.plot_navigation`` and
``periodic_not_circular_plots.plot_beta_fit_ppc``) with the notebooks'
arguments. Differences from the notebook run, all for reproducibility:

* mathtext is set in Arial (``mathtext.fontset = "custom"``); the policy
  notebook's style asks for STIX, which is not Arial;
* the posterior predictive draw uses ``random_seed=PPC_SEED`` (the notebook
  passes no seed, so its bands differ by Monte-Carlo noise between runs);
* PDFs are written without a creation date, so reruns are byte-identical.

Usage::

    python notebooks/paper_model_figures.py --output-dir OUT \
        --data-root .cache/paper/locust-decision/<rev>/unwrap-data \
        --font-dir /path/to/arial [--only vonmises_navigation periodic_beta_fit]

``--data-root`` is a directory holding the pinned files under their
repository paths (``fit_cache/`` and ``black_bears/``), such as the one
``tools/reproduce_paper.py`` prepares; an unwrap-data checkout must be at
``DATA_REVISION``.
A ``paper_model_figures.json`` provenance file is written next to the figures.
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import json
import platform
import subprocess
import sys
import types
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))

FIGURES = ("vonmises_navigation", "periodic_beta_fit", "black_bear_activity")

#: unwrap-data revision the stored fit comes from, and the SHA-256 of every
#: file read from it.
DATA_REVISION = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
DATA_SHA256 = {
    "fit_cache/periodic_not_circular_fit.nc":
        "5c2a7ce25f70a62889140a05b098c7941556bd2de6a37600233c9c720624d728",
    "fit_cache/periodic_not_circular_fit.meta.json":
        "2c95d10e5d564d0a74c806b40d3da20bddf413608b0312c8c1f38a9a653ab323",
}

#: The black bear fit of periodic_not_circular.ipynb, published in
#: jgraving/unwrap-fits after the fits moved there (jgraving/unwrap#467),
#: and the occasion table it was fit to, from unwrap-data.
BEAR_FITS_REPO = "jgraving/unwrap-fits"
BEAR_FITS_REVISION = "f3bf1ade958c07bf865e6670ed346fc27e81b8a3"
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

#: Seed of the notebook's simulated data (``SEED`` in periodic_not_circular.ipynb).
PERIODIC_SEED = 42
#: Seed of the posterior predictive draws (the notebook passes none).
PPC_SEED = 42

PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None,
                "Producer": None}
ARIAL_MATHTEXT = {
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.tt": "Arial",
    "mathtext.cal": "Arial",
    "mathtext.fallback": None,
}


class InputError(RuntimeError):
    """A pinned input is missing or does not match its checksum."""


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


def save_pdf(fig, path: Path) -> None:
    # Same call as unwrap.plots.save_figure (the notebooks' saver), plus
    # metadata without dates so the file is reproducible.
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01,
                transparent=False, metadata=PDF_METADATA)


# ---------------------------------------------------------------------------
# vonmises_navigation.pdf  (normative_mechanistic.ipynb)
# ---------------------------------------------------------------------------
def vonmises_navigation(out: Path) -> dict:
    import normative_mechanistic_plots as plots

    mpl.rcdefaults()
    plots.set_style()
    mpl.rcParams.update(ARIAL_MATHTEXT)

    # Cell "Von Mises steering policy" / "Config", verbatim.
    def goal_heading(x, y):
        d = y - x
        return np.arctan2(d[1], d[0])

    def vonmises_pdf(theta, mu, kappa):
        return np.exp(kappa * np.cos(theta - mu)) / (2.0 * np.pi * np.i0(kappa))

    x_start = np.array([0.0, 0.0], dtype=np.float32)
    target = np.array([0.0, 10.0], dtype=np.float32)
    kappas = np.array([0, 0.5, 2, 5], dtype=np.float32)
    T_steps, step_len, num_traj, rng_seed = 300, 0.15, 10, 12345
    R_policy, amp = 1.75, 1.0

    # Cell "Top row" / "Bottom row", verbatim.
    theta_grid = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
    mu0 = goal_heading(x_start, target)
    radials = []
    for kappa in kappas:
        pdf = vonmises_pdf(theta_grid, mu=mu0, kappa=float(kappa)).astype(np.float32)
        radials.append(R_policy + amp * (pdf - pdf.min()) / (pdf.max() - pdf.min() + 1e-12))

    trajectories = []
    for i, kappa in enumerate(kappas):
        rng = np.random.default_rng(rng_seed + i)
        M = num_traj
        pos = np.empty((T_steps + 1, M, 2), dtype=np.float32)
        pos[0, :, :] = x_start[None, :]
        for t in range(T_steps):
            x_t = pos[t]
            mu_t = np.arctan2(target[None, 1] - x_t[:, 1], target[None, 0] - x_t[:, 0])
            th_t = rng.vonmises(mu=mu_t, kappa=float(kappa), size=M).astype(np.float32)
            pos[t + 1] = x_t + np.stack([np.cos(th_t), np.sin(th_t)], axis=-1) * step_len
        trajectories.append(pos)

    fig = plots.plot_navigation(x_start, target, kappas, theta_grid, radials, trajectories,
                                R_policy=R_policy, amp=amp, save=False)
    path = out / "vonmises_navigation.pdf"
    save_pdf(fig, path)
    plt.close(fig)
    return {"source": "notebooks/normative_mechanistic.ipynb via normative_mechanistic_plots.plot_navigation",
            "seeds": {"trajectories": [rng_seed + i for i in range(len(kappas))]},
            "inputs": {}}


# ---------------------------------------------------------------------------
# periodic_beta_fit.pdf  (periodic_not_circular.ipynb)
# ---------------------------------------------------------------------------
def check_data_root(data_root: Path) -> dict:
    if data_root is None:
        raise InputError("--data-root (the pinned unwrap-data checkout) is required "
                         "for periodic_beta_fit")
    data_root = Path(data_root).resolve()
    head = None
    if (data_root / ".git").exists():
        head = subprocess.check_output(["git", "-C", str(data_root), "rev-parse", "HEAD"],
                                       text=True).strip()
        if head != DATA_REVISION:
            raise InputError(f"{data_root} is at {head}, expected {DATA_REVISION}")
    inputs = {}
    for rel, expected in DATA_SHA256.items():
        p = data_root / rel
        if not p.is_file():
            raise InputError(f"missing pinned input {p}")
        got = sha256(p)
        if got != expected:
            raise InputError(f"checksum mismatch for {p}: {got} != {expected}")
        inputs[f"unwrap-data@{DATA_REVISION}:{rel}"] = got
    return {"inputs": inputs, "checkout_head": head}


def periodic_beta_fit(out: Path, data_root: Path) -> dict:
    import pymc as pm
    import pytensor.tensor as pt
    import xarray

    import periodic_not_circular_plots as plots

    pinned = check_data_root(data_root)
    data_root = Path(data_root).resolve()

    # rcParams back to the defaults the notebook kernel starts from, then
    # the notebook's style.
    mpl.rcdefaults()
    plots.set_style()

    # Cell "Simulate example data", verbatim.
    SEED = PERIODIC_SEED
    np.random.seed(SEED)
    num_points = 1000
    time = np.linspace(0, 24, num_points)
    mu_alpha_true, mu_sin_true, mu_cos_true = 0.5, 2.0, 1.5
    phi_alpha_true, phi_sin_true, phi_cos_true = 2.0, 1.0, 0.5
    linear_mu_true = (mu_alpha_true + mu_sin_true * np.sin(2 * np.pi * time / 24)
                      + mu_cos_true * np.cos(2 * np.pi * time / 24))
    mu_true = 1 / (1 + np.exp(-linear_mu_true))
    linear_phi_true = (phi_alpha_true + phi_sin_true * np.sin(2 * np.pi * time / 24)
                       + phi_cos_true * np.cos(2 * np.pi * time / 24))
    phi_true = np.log1p(np.exp(linear_phi_true))
    activity = np.random.beta(mu_true * phi_true, (1 - mu_true) * phi_true)

    # Model cell, verbatim (built only to draw the posterior predictive).
    with pm.Model() as model:
        mu_alpha = pm.Normal("mu_alpha", mu=0, sigma=1)
        mu_sin = pm.Normal("mu_sin", mu=2, sigma=1)
        mu_cos = pm.Normal("mu_cos", mu=2, sigma=1)
        phi_alpha = pm.Normal("phi_alpha", mu=1, sigma=1)
        phi_sin = pm.Normal("phi_sin", mu=1, sigma=1)
        phi_cos = pm.Normal("phi_cos", mu=0, sigma=1)
        linear_mu = mu_alpha + mu_sin * np.sin(2 * np.pi * time / 24) + mu_cos * np.cos(2 * np.pi * time / 24)
        mu = pm.Deterministic("mu", pm.math.sigmoid(linear_mu))
        linear_phi = phi_alpha + phi_sin * np.sin(2 * np.pi * time / 24) + phi_cos * np.cos(2 * np.pi * time / 24)
        phi = pm.Deterministic("phi", pt.softplus(linear_phi))
        alpha_beta = pm.Deterministic("alpha_beta", mu * phi)
        beta_beta = pm.Deterministic("beta_beta", (1 - mu) * phi)
        pm.Beta("activity_obs", alpha=alpha_beta, beta=beta_beta, observed=activity)

    # The stored fit (what fit_cache.load_snapshot reads: the netCDF DataTree).
    meta = json.loads((data_root / "fit_cache/periodic_not_circular_fit.meta.json").read_text())
    expect = {"model": "periodic_not_circular", "seed": SEED, "tune": 1000, "draws": 1000}
    bad = {k: (meta["extra"].get(k), v) for k, v in expect.items() if meta["extra"].get(k) != v}
    if bad:
        raise InputError(f"periodic_not_circular_fit metadata mismatch: {bad}")
    trace = xarray.open_datatree(data_root / "fit_cache/periodic_not_circular_fit.nc")
    trace = trace.load()
    trace.close()
    stored_obs = np.asarray(trace["observed_data"]["activity_obs"].values)
    if not np.array_equal(stored_obs, activity):
        raise InputError("the stored fit's observed data differ from the regenerated "
                         "simulation (seed 42)")

    # Seed the posterior predictive draw (the notebook's helper passes no
    # seed): the helper calls ``pm.sample_posterior_predictive`` through its
    # module's ``pm``, so it gets a seeded wrapper here, nothing else changes.
    seeded = functools.partial(pm.sample_posterior_predictive, random_seed=PPC_SEED)
    plots.pm = types.SimpleNamespace(sample_posterior_predictive=seeded)
    try:
        fig = plots.plot_beta_fit_ppc(time, activity, model, trace, save=False)
    finally:
        plots.pm = pm
    path = out / "periodic_beta_fit.pdf"
    save_pdf(fig, path)
    plt.close(fig)
    return {"source": "notebooks/periodic_not_circular.ipynb via "
                      "periodic_not_circular_plots.plot_beta_fit_ppc",
            "seeds": {"simulated_data": SEED, "posterior_predictive": PPC_SEED},
            "observed_data_matches_stored_fit": True,
            "data_revision": DATA_REVISION,
            **pinned}


# ---------------------------------------------------------------------------
# black_bear_activity.pdf  (periodic_not_circular.ipynb)
# ---------------------------------------------------------------------------
def check_files(root: Path, hashes: dict, label: str) -> dict:
    found = {}
    for rel, expected in hashes.items():
        p = Path(root) / rel
        if not p.is_file():
            raise InputError(f"missing pinned input {p}")
        got = sha256(p)
        if got != expected:
            raise InputError(f"checksum mismatch for {p}: {got} != {expected}")
        found[f"{label}:{rel}"] = got
    return found


def black_bear_activity(out: Path, data_root: Path) -> dict:
    """The notebook's black bear model and figure cells, on the stored fit."""
    import bambi as bmb

    import periodic_not_circular_plots as plots
    import periodic_not_circular_preprocess as preprocess
    from unwrap import fit_cache

    if data_root is None:
        raise InputError("--data-root (holding fit_cache/ and black_bears/) is required "
                         "for black_bear_activity")
    data_root = Path(data_root).resolve()
    inputs = {**check_files(data_root, BEAR_FIT_SHA256,
                            f"{BEAR_FITS_REPO}@{BEAR_FITS_REVISION}"),
              **check_files(data_root, BEAR_DATA_SHA256,
                            f"jgraving/unwrap-data@{BEAR_DATA_REVISION}")}

    mpl.rcdefaults()
    plots.set_style()

    # Cells "Read the authors' occasion table" and the model cell, verbatim.
    bears = preprocess.load_black_bear_occasions(data_root)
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
    fit_cache.check_data(table, meta["data_sha256"],
                         rows_path=fits / "periodic_black_bear_fit.rows.json.gz",
                         label="black bear occasions")
    trace = fit_cache.load_snapshot("periodic_black_bear_fit", expect=BEAR_META,
                                    directory=fits)
    bear_model.build()

    # Cell "bear_curves = ..." (posterior median and HDI; no random draws).
    curves = plots.black_bear_activity(bear_model, trace)
    fig = plots.plot_black_bear_activity(curves, save=False)
    path = out / "black_bear_activity.pdf"
    save_pdf(fig, path)
    plt.close(fig)
    return {"source": "notebooks/periodic_not_circular.ipynb via "
                      "periodic_not_circular_plots.plot_black_bear_activity",
            "fit_meta": BEAR_META, "inputs": inputs}


def git_revision() -> dict:
    try:
        rev = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"],
                                      text=True).strip()
        dirty = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain",
                                         "--untracked-files=no"], text=True).strip()
        return {"revision": rev, "dirty": bool(dirty)}
    except (OSError, subprocess.CalledProcessError):
        return {"revision": None, "dirty": None}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--data-root", type=Path, default=None,
                    help="the unwrap-data checkout at the pinned revision (holds fit_cache/)")
    ap.add_argument("--font-dir", type=Path, default=None,
                    help="directory with Arial .ttf files")
    ap.add_argument("--only", nargs="+", choices=FIGURES, default=list(FIGURES))
    a = ap.parse_args(argv)

    fonts = register_arial(a.font_dir)
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)

    figures = {}
    for name in FIGURES:
        if name not in a.only:
            continue
        if name == "vonmises_navigation":
            info = vonmises_navigation(out)
        elif name == "periodic_beta_fit":
            info = periodic_beta_fit(out, a.data_root)
        else:
            info = black_bear_activity(out, a.data_root)
        pdf = out / f"{name}.pdf"
        info["output"] = pdf.name
        info["sha256"] = sha256(pdf)
        figures[name] = info
        print(f"wrote {pdf}")

    provenance = {
        "script": "notebooks/paper_model_figures.py",
        "code": git_revision(),
        "font_family": "Arial",
        "font_files": {Path(f).name: sha256(Path(f)) for f in fonts},
        "versions": {p: version(p) for p in ("numpy", "matplotlib", "pymc", "pytensor",
                                             "arviz", "xarray", "bambi",
                                             "unwrap-circular")},
        "python": platform.python_version(),
        "figures": figures,
    }
    (out / "paper_model_figures.json").write_text(json.dumps(provenance, indent=1) + "\n")


if __name__ == "__main__":
    main()
