"""Rebuild the paper's figures and numbers from pinned fit caches.

One command (issue #259):

    python tools/reproduce_paper.py --font-dir /path/to/arial --paper-repo ../paper

Every figure is drawn by a script: in its study's folder in ``notebooks/``, or in
``simulations/`` or ``paper_figures/`` if it belongs to no notebook. These are the publication-figure
scripts, and for the figures the notebooks draw (supplements, examples) a
script that calls the notebook's own plot functions on the stored fits.
Each script reads its data from ``jgraving/unwrap-data`` and its model fits
from ``jgraving/unwrap-fits`` (or unwrap-data's history) at pinned revisions,
and checks them against SHA-256 checksums: the scripts that pin their inputs
fetch them with ``--download``, and this driver pins the rest (a sparse
unwrap-data checkout holding the pinned fits, and the zebra group fits) in
:data:`LOCUST_DECISION_PIN` and :func:`zebra_group_fits`. Nothing is
sampled or refit; posterior-predictive draws use fixed seeds. A missing
file, a checksum mismatch, a failing script, a missing output, or a
font other than Arial in a PDF (or the code font of the graphical abstract) fails that figure, and the run exits non-zero.
``SOURCE_DATE_EPOCH`` is fixed, so a rerun writes byte-identical files.

Figures with no code (:data:`STATIC_ARTWORK`) and figures whose inputs this
repository does not hold (:data:`NOT_REPRODUCED`) are listed in the
manifest and the run summary.

Outputs go to ``--out`` (default ``build/paper``):

* ``figures/``  the figures under the file names the paper uses
  (its ``figures/`` folder); with ``--paper-repo`` they are
  also copied into that checkout's ``figures/``;
* ``numbers/``  each script's provenance and summary JSON (the numbers
  quoted in the text);
* ``raw/``      each script's own export directory;
* ``manifest.json``  code revision, pins, the command per figure, its run
  time, and the SHA-256 of every output, plus whether each figure matches
  the copy in ``--paper-repo`` byte for byte.

Run from anywhere; the paths are resolved against the repository root.
"""
from __future__ import annotations

import argparse
import ast
import json
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from unwrap import pinned
from unwrap.plots.export import check_pdf_fonts
from unwrap.pinned import sha256

REPO = Path(__file__).resolve().parents[1]
NB = REPO / "notebooks"
DATA_REPO = "jgraving/unwrap-data"

#: Locust direction fits (bimodal and unimodal) read by
#: ``locust_decision/figures.py`` through ``UNWRAP_DATA_ROOT``. The script
#: also reads the directional trajectories from the same checkout, and the
#: zebra figure reads every zebra trajectory from it (``--data-root``), so
#: the whole checkout is pinned to this commit (jgraving/unwrap-data#12,
#: which adds four missing order and density files) and the fit files are
#: checked against these hashes.
LOCUST_DECISION_PIN = {
    "revision": "4b566bc18e07f0e2b9124c122a54ad3f7c0f63e4",
    "sha256": {
        "fit_cache/locust_direction_bimodal.nc":
            "d6b78012d36cb92c6b12dc595256720743b5a47089ab91de376ecfb437abcb66",
        "fit_cache/locust_direction_bimodal.meta.json":
            "9a9858dd721dea8288dea394c876dbd83a7adcfda7e5c81a375615d7703e5565",
        "fit_cache/locust_direction_unimodal.nc":
            "4cae3d3bf62562d44fc4ad3452ab0de2c17ca1283d828f1bc0f7599e57bda749",
        "fit_cache/locust_direction_unimodal.meta.json":
            "8e132e7b81e35c2fa954024d2e48fc36494e892120b1b510d57d606e38adc2fa",
    },
}

#: Cache folder of the pinned checkout. The name predates the locust study's
#: rename to ``locust_decision`` and is kept so a cache filled by an earlier
#: run (including ``--offline`` runs) is still found.
CHECKOUT_CACHE_KEY = "locust-direction"

#: Fixed date (2026-01-01 UTC) for the metadata of every rendered file.
SOURCE_DATE_EPOCH = "1767225600"

SIMULATION_RUNS = REPO / "assets" / "simulations" / "runs" / "results.tar.gz"
SCENARIO_RUNS = (SIMULATION_RUNS.with_name("scenarios.tar.xz"),
                 SIMULATION_RUNS.with_name("scenarios_locust_directions.tar.xz"))


class ReproductionError(RuntimeError):
    """A pinned input or an expected output is missing or wrong."""


def module_constants(path: Path, *names: str) -> dict:
    """Read literal module-level constants without importing the module."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id in names:
                    found[target.id] = ast.literal_eval(node.value)
    missing = set(names) - set(found)
    if missing:
        raise ReproductionError(f"{path}: constants not found: {sorted(missing)}")
    return found


# ---------------------------------------------------------------------------
# inputs this driver pins itself
# ---------------------------------------------------------------------------
def pinned_fit_hashes() -> dict[str, str]:
    """Every ``fit_cache/`` file the study scripts pin, ``{path: sha256}``.

    Read from the literal ``"fit_cache/...": "<sha256>"`` entries in
    ``notebooks/`` (and :data:`LOCUST_DECISION_PIN`), so a pin added to a
    script is picked up here. A path pinned to two different hashes is an
    error. ``bear_activity/figures.py`` is left out: its fit is pinned to an
    unwrap-fits commit that the checkout's sources do not hold, and
    :func:`bear_inputs` fetches it into its own directory.
    """
    import re

    entry = re.compile(r"""["'](fit_cache/[^"']+)["']\s*:\s*["']([0-9a-f]{64})["']""")
    found: dict[str, str] = dict(LOCUST_DECISION_PIN["sha256"])
    for path in sorted(NB.rglob("*.py")):
        if path == NB / "bear_activity" / "figures.py":
            continue
        for relative, digest in entry.findall(path.read_text(encoding="utf-8")):
            if found.setdefault(relative, digest) != digest:
                raise ReproductionError(f"{relative} is pinned to two checksums "
                                        f"(second in {path.relative_to(REPO)})")
    return found


def _is_sparse(checkout: Path) -> bool:
    out = subprocess.run(["git", "-C", str(checkout), "config", "--bool",
                          "core.sparseCheckout"], capture_output=True, text=True)
    return out.stdout.strip() == "true"


def locust_decision_checkout(cache: Path, offline: bool) -> Path:
    """A checkout of unwrap-data at :data:`LOCUST_DECISION_PIN`.

    Returns the directory to use as ``UNWRAP_DATA_ROOT`` (the checkout is
    its ``unwrap-data`` child, the layout ``unwrap.datasets`` expects).

    The fits moved to ``jgraving/unwrap-fits`` (jgraving/unwrap#467), so a
    new checkout is sparse: it holds the data at the pinned revision but no
    ``fit_cache/`` (about 1.4 GB instead of 5 GB). The fits the scripts pin
    (:func:`pinned_fit_hashes`) are then downloaded into its ``fit_cache/``
    by :func:`unwrap.pinned.fetch`, from unwrap-fits, and checked. A full
    checkout cached by an earlier run is used as it is.
    """
    pin = LOCUST_DECISION_PIN
    data_root = cache / CHECKOUT_CACHE_KEY / pin["revision"]
    checkout = data_root / "unwrap-data"
    if not (checkout / ".git").is_dir():
        if offline:
            raise ReproductionError(f"Missing pinned checkout {checkout} (--offline)")
        checkout.mkdir(parents=True, exist_ok=True)
        git = ["git", "-C", str(checkout)]
        subprocess.run([*git, "init", "-q"], check=True)
        subprocess.run([*git, "remote", "add", "origin",
                        f"https://github.com/{DATA_REPO}.git"], check=True)
        subprocess.run([*git, "config", "remote.origin.promisor", "true"], check=True)
        subprocess.run([*git, "config", "remote.origin.partialclonefilter", "blob:none"],
                       check=True)
        subprocess.run([*git, "sparse-checkout", "set", "--no-cone", "/*", "!/fit_cache/"],
                       check=True)
        subprocess.run([*git, "fetch", "--depth", "1", "--filter=blob:none", "origin",
                        pin["revision"]], check=True)
        subprocess.run([*git, "checkout", "-q", "--detach", "FETCH_HEAD"], check=True)
    head = subprocess.check_output(["git", "-C", str(checkout), "rev-parse", "HEAD"],
                                   text=True).strip()
    if head != pin["revision"]:
        raise ReproductionError(f"{checkout} is at {head}, expected {pin['revision']}")
    sparse = _is_sparse(checkout)
    # in a sparse checkout fit_cache/ holds the downloaded fits, which are
    # checked against their pins below rather than against the revision
    scope = ["--", ".", ":(exclude)fit_cache"] if sparse else []
    dirty = subprocess.check_output(["git", "-C", str(checkout), "status", "--porcelain",
                                     "--untracked-files=no", *scope], text=True).strip()
    if dirty:
        raise ReproductionError(f"{checkout} has local changes:\n{dirty}")
    if sparse:
        hashes = pinned_fit_hashes()
        if not offline:
            # a refit keeps its file name: drop downloads of the earlier fit
            for relative, expected in hashes.items():
                path = checkout / relative
                if path.is_file() and sha256(path) != expected:
                    path.unlink()
        try:
            pinned.fetch(checkout, hashes, pin["revision"],
                         download=not offline)
        except (FileNotFoundError, ValueError) as exc:
            raise ReproductionError(f"{exc} (--offline)" if offline else str(exc)) from exc
    for relative, expected in pin["sha256"].items():
        if sha256(checkout / relative) != expected:
            raise ReproductionError(f"Checksum mismatch: {checkout / relative}")
    return data_root


def bear_inputs(cache: Path, offline: bool) -> Path:
    """The pinned inputs ``bear_activity/figures.py`` reads, by themselves.

    A plain directory holding only the script's pinned files, downloaded and
    checked: the black bear fit (``BEAR_FIT_SHA256``, from unwrap-fits at
    ``BEAR_FITS_REVISION``) and the bear occasion table
    (``BEAR_DATA_SHA256``, from unwrap-data at ``BEAR_DATA_REVISION``).
    """
    const = module_constants(NB / "bear_activity" / "figures.py",
                             "BEAR_FITS_REVISION", "BEAR_FIT_SHA256",
                             "BEAR_DATA_REVISION", "BEAR_DATA_SHA256")
    root = cache / "bear-activity"
    try:
        pinned.fetch(root, const["BEAR_FIT_SHA256"], const["BEAR_FITS_REVISION"],
                     download=not offline, repo=pinned.FITS_REPO)
        pinned.fetch(root, const["BEAR_DATA_SHA256"], const["BEAR_DATA_REVISION"],
                     download=not offline)
    except (FileNotFoundError, ValueError) as exc:
        raise ReproductionError(f"{exc} (--offline)" if offline else str(exc)) from exc
    return root


def zebra_group_fits(cache: Path, offline: bool) -> Path:
    """The five step-level zebra fits the zebra figure reads.

    Their hashes and revisions are the ones ``zebra_group_escape/figures.py``
    pins (``GROUP_FIT_HASHES``; M0-M2 at ``GROUP_FIT_REVISION``, M3 and M4
    at ``GROUP_FIT_M3_REVISION``, of ``GROUP_FIT_REPO``), so the figure
    script checks them again.
    """
    const = module_constants(NB / "zebra_group_escape" / "figures.py", "GROUP_FIT_HASHES",
                             "GROUP_FIT_REVISION", "GROUP_FIT_M3_REVISION", "GROUP_FIT_REPO")
    revisions = (const["GROUP_FIT_REVISION"], const["GROUP_FIT_M3_REVISION"])
    repo = const["GROUP_FIT_REPO"]
    root = cache / "zebra-group-fits"
    fit_dir = root / "fit_cache"
    for name, expected in const["GROUP_FIT_HASHES"].items():
        files = {f"fit_cache/{name}": expected}
        if offline or (fit_dir / name).exists():
            try:
                pinned.fetch(root, files, revisions[0], repo=repo)
            except (FileNotFoundError, ValueError) as exc:
                raise ReproductionError(f"{exc} (--offline)" if offline else str(exc)) from exc
            continue
        errors = []
        for revision in revisions:
            try:
                pinned.fetch(root, files, revision, download=True, repo=repo)
                break
            except Exception as exc:  # 404 at one revision, try the next
                errors.append(f"{revision}: {exc}")
        else:
            raise ReproductionError(f"{name} not found at a pinned revision:\n  "
                                    + "\n  ".join(errors))
    return fit_dir


def zebra_before_after_fit(cache: Path, offline: bool) -> Path:
    """The fit of the zebra figure's panel b, pinned in
    ``zebra_group_escape/before_after.py``."""
    const = module_constants(NB / "zebra_group_escape" / "before_after.py", "PIN_FILE",
                             "PIN_REVISION", "PIN_SHA256")
    root = cache / "zebra-before-after"
    try:
        pinned.fetch(root, {const["PIN_FILE"]: const["PIN_SHA256"]}, const["PIN_REVISION"],
                     download=not offline, repo=pinned.FITS_REPO)
    except (OSError, ValueError) as exc:
        raise ReproductionError(f"{exc} (--offline)" if offline else str(exc)) from exc
    return root / const["PIN_FILE"]


def simulation_runs(cache: Path, archives: tuple = (SIMULATION_RUNS,),
                    folders: tuple = ("glmm", "mixture")) -> Path:
    """The committed per-dataset results of the simulations, unpacked into one folder."""
    runs = cache / "simulation-recovery" / "-".join(sha256(a)[:16] for a in archives)
    if not all((runs / sub).is_dir() for sub in folders):
        runs.mkdir(parents=True, exist_ok=True)
        for archive in archives:
            with tarfile.open(archive) as tar:
                tar.extractall(runs, filter="data")
    for sub in folders:
        if not (runs / sub).is_dir():
            raise ReproductionError(f"{', '.join(map(str, archives))}: no {sub}/ results")
    return runs


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------
#: Figures in the paper that have no code anywhere: drawn by hand, kept as
#: static artwork in the paper repository and never regenerated here.
STATIC_ARTWORK = {
    "locust_vr_schematic.pdf": "schematic of the locust virtual-reality setup",
    "unwrap-model-map.tex": "TikZ diagram, compiled with the paper",
}

#: Figures in the paper drawn from results this repository does not hold
#: (yet), with the reason; listed in the manifest and the run summary.
NOT_REPRODUCED: dict[str, str] = {}


def paper_figure_files(paper_repo: Path) -> set[str]:
    """Files under ``figures/`` that the manuscript includes.

    Reads every ``\\includegraphics`` outside a comment in the paper's
    top-level ``.tex`` files.
    """
    import re
    names = set()
    pattern = re.compile(r"\\includegraphics(?:\[[^\]]*\])?\{figures/([^}]+)\}")
    for tex in sorted(paper_repo.glob("*.tex")):
        for line in tex.read_text(encoding="utf-8", errors="replace").splitlines():
            code = re.split(r"(?<!\\)%", line, maxsplit=1)[0]
            names.update(pattern.findall(code))
    return names


def unaccounted_figures(paper_repo: Path, plan: list) -> list[str]:
    """Figures the manuscript includes that no target, static artwork or
    :data:`NOT_REPRODUCED` entry accounts for."""
    known = {dst for t in plan for dst in t.figures.values()}
    known |= set(STATIC_ARTWORK) | set(NOT_REPRODUCED)
    return sorted(paper_figure_files(paper_repo) - known)

TARGET_NAMES = ("graphical-abstract", "beetle-light-pollution", "zebra-group-escape", "locust-marching",
                "locust-marching-model-comparison", "locust-decision", "bat-homing", "bat-homing-goalward-sweep",
                "bat-homing-onset-examples",
                "bat-homing-individual-ppc", "bat-homing-field-sensitivity", "bat-homing-hmm",
                "periwinkle-rotation", "heading-autocorrelation",
                "heading-autocorrelation-step-length", "simulation-recovery", "simulation-scenarios",
                "simulation-locust-steps",
                "beetle-light-pollution-supplements", "zebra-group-escape-supplements",
                "locust-marching-supplements",
                "locust-decision-supplements", "normative-mechanistic", "bear-activity",
                "example-figures",
                "interpretation-cartoons", "kappa-reference", "sandhopper")

#: paper figures drawn by the notebook-figure scripts, under the paper's names
LOCUST_DENSITY_SUPPLEMENTS = (
    "order_density_pairwise_trajectories_only.pdf", "trajectories_order_by_density_grid.pdf",
    "mean_vectors_order_by_density_grid.pdf", "order_density_polar_pdfs_grid.pdf",
    "order_density_condition_ppc.pdf", "order_density_individual_cell_ppc.pdf")
LOCUST_DECISION_SUPPLEMENTS = (
    "locust_directional_individual_ppc.pdf", "locust_elpd_by_individual_ab.pdf",
    "locust_directional_hypothesis_individual_ab.pdf")


@dataclass
class Target:
    name: str
    #: path of the script in the repository
    script: str
    #: export file name -> file name in the paper's figures/
    figures: dict
    #: export files holding the figure's numbers
    numbers: tuple = ()
    font_dir_flag: bool = True
    #: the script writes its provenance JSON only to ``--snapshot-dir``;
    #: point that at the export directory instead of the committed assets
    snapshot_to_export: bool = False
    extra_args: list = field(default_factory=list)
    env: dict = field(default_factory=dict)
    #: the script's subcommand, passed before its options (a study script
    #: such as ``locust_decision/figures.py`` draws several figures)
    subcommand: str | None = None
    #: font families its PDFs may use besides Arial, as named in the PDF
    other_fonts: tuple = ()


def targets(cache: Path, offline: bool, only: set | None,
            prepare: bool = True) -> list[Target]:
    """The figure targets; ``prepare=False`` skips fetching their pinned inputs."""
    download = [] if offline else ["--download"]
    want = (lambda name: only is None or name in only)
    out = [
        Target("graphical-abstract", "paper_figures/graphical_abstract/figure.py",
               {f"graphical_abstract.{ext}": f"Graphical Abstract.{ext}"
                for ext in ("pdf", "png", "svg")},
               numbers=("graphical_abstract.json",),
               other_fonts=("DejaVuSansMono",)),  # its code window (AGENTS.md)
        Target("beetle-light-pollution", "notebooks/beetle_light_pollution/figures.py",
               {**{f"beetles_publication.{ext}": f"BeetlesModel.{ext}"
                   for ext in ("pdf", "png", "svg")},
                "beetles_density_supplement.pdf": "beetle_floodlight_density.pdf"},
               numbers=("beetles_publication.json",), extra_args=download,
               subcommand="composite"),
        Target("zebra-group-escape", "notebooks/zebra_group_escape/figures.py",
               {"zebra_publication.pdf": "zebra_circ_stats_figure.pdf",
                "zebra_publication.png": "zebra_circ_stats_figure.png"},
               numbers=("zebra_publication.json",), subcommand="composite"),
        Target("locust-marching", "notebooks/locust_marching/figures.py",
               {"locust_density_publication.pdf": "locust_density_order_figure.pdf",
                "locust_density_publication.png": "locust_density_order_figure.png"},
               numbers=("locust_density_publication.json",), extra_args=download,
               subcommand="composite"),
        Target("locust-marching-model-comparison", "notebooks/locust_marching/figure_model_comparison.py",
               {"locust_model_comparison.pdf": "supp_locust_model_comparison.pdf"},
               numbers=("locust_model_comparison.json",), extra_args=download),
        Target("locust-decision", "notebooks/locust_decision/figures.py",
               {"locust_circ_stats_figure.pdf": "locust_circ_stats_figure.pdf"},
               numbers=("locust_circ_stats_figure.json",), font_dir_flag=False,
               snapshot_to_export=True, subcommand="composite"),
        Target("bat-homing", "notebooks/bat_homing/figures.py",
               {"bat_composite.pdf": "goldshtein_bat_figure.pdf",
                "bat_composite.png": "goldshtein_bat_figure.png",
                "bat_directedness_curves.pdf": "goldshtein_bat_directedness_curves.pdf",
                "bat_directedness_curves.png": "goldshtein_bat_directedness_curves.png"},
               numbers=("bat_layout_review.json",), extra_args=download),
        Target("bat-homing-goalward-sweep", "notebooks/bat_homing/goalward_sweep.py",
               {"bat_goalward_sweep.pdf": "goldshtein_bat_goalward_sweep.pdf",
                "bat_goalward_sweep.png": "goldshtein_bat_goalward_sweep.png"},
               numbers=("bat_goalward_sweep.json",),
               extra_args=["--data-root",
                           str(REPO / ".cache/goldshtein-bats-figure" / pinned.FITS_REVISION), *download]),
        Target("bat-homing-onset-examples", "notebooks/bat_homing/onset_examples.py",
               {"bat_onset_examples.pdf": "goldshtein_bat_onset_examples.pdf",
                "bat_onset_examples.png": "goldshtein_bat_onset_examples.png"},
               numbers=("bat_onset_examples.json",),
               extra_args=["--data-root",
                           str(REPO / ".cache/goldshtein-bats-figure" / pinned.FITS_REVISION), *download]),
        Target("bat-homing-individual-ppc", "notebooks/bat_homing/individual_ppc.py",
               {"bat_individual_ppc.pdf": "goldshtein_bat_individual_ppc.pdf",
                "bat_individual_ppc.png": "goldshtein_bat_individual_ppc.png"},
               numbers=("bat_individual_ppc.json",), extra_args=download),
        Target("bat-homing-field-sensitivity", "notebooks/bat_homing/checks/lake_reference.py",
               {"bat_field_sensitivity.pdf": "goldshtein_bat_field_sensitivity.pdf",
                "bat_field_sensitivity.png": "goldshtein_bat_field_sensitivity.png"},
               numbers=("bat_field_sensitivity.json",), extra_args=download),
        Target("bat-homing-hmm", "notebooks/bat_homing/checks/hmm/figure.py",
               {"bat_hmm.pdf": "bat_hmm_appendix.pdf", "bat_hmm.png": "bat_hmm_appendix.png"}),
        Target("periwinkle-rotation", "notebooks/periwinkle_rotation/figures.py",
               {"periwinkles_multipanel.pdf": "periwinkles_multipanel.pdf"},
               numbers=("periwinkles_multipanel.json",), extra_args=download),
        Target("heading-autocorrelation", "notebooks/correlated_steps/figures.py",
               {f"{stem}.{ext}": f"{stem}.{ext}"
                for stem in ("supp_autocorrelation", "supp_thinning_robustness")
                for ext in ("pdf", "png")},
               numbers=("heading_autocorrelation.json",), extra_args=download),
        Target("heading-autocorrelation-step-length", "notebooks/correlated_steps/figures.py",
               {f"{stem}.{ext}": f"{stem}.{ext}"
                for stem in ("supp_step_length_choice", "supp_zebra_step_length")
                for ext in ("pdf", "png")},
               numbers=("step_length.json", "zebra_step_length.json"), extra_args=download,
               subcommand="step-length"),
        Target("simulation-recovery", "simulations/figures.py",
               {"simulation_recovery.pdf": "simulation_recovery.pdf",
                "simulation_recovery.png": "simulation_recovery.png"},
               numbers=("simulation_recovery.json",)),
        Target("simulation-scenarios", "simulations/scenario_figures.py",
               {f"simulation_{stem}.{ext}": f"simulation_{stem}.{ext}"
                for stem in ("individuals", "mixtures", "correlated_steps", "locust_directions")
                for ext in ("pdf", "png")},
               numbers=("scenario_checks.csv", "scenario_parameters.csv",
                        "scenario_selection.csv")),
        Target("simulation-locust-steps", "simulations/locust_steps.py",
               {f"simulation_locust_steps.{ext}": f"simulation_locust_steps.{ext}"
                for ext in ("pdf", "png")},
               numbers=("simulation_locust_steps.csv",), subcommand="figure"),
        # figures the notebooks draw: the same plot functions, called on the
        # pinned fits (no refit; posterior-predictive draws use fixed seeds)
        Target("beetle-light-pollution-supplements", "notebooks/beetle_light_pollution/figures.py",
               {"beetle_ppc_OFF_ON.pdf": "beetle_ppc_OFF_ON.pdf"},
               numbers=("beetle_light_pollution_supplements.json",),
               subcommand="supplements"),
        Target("zebra-group-escape-supplements", "notebooks/zebra_group_escape/figures.py",
               {n: n for n in ("zebra_ppc.png", "zebra_density_curves.png",
                               "zebra_joint_density.png")},
               numbers=("zebra_group_escape_supplements.json",),
               subcommand="supplements"),
        Target("locust-marching-supplements", "notebooks/locust_marching/figures.py",
               {n: n for n in LOCUST_DENSITY_SUPPLEMENTS},
               numbers=("locust_density_supplement_figures.json",),
               subcommand="supplements"),
        Target("locust-decision-supplements", "notebooks/locust_decision/figures.py",
               {n: n for n in LOCUST_DECISION_SUPPLEMENTS},
               numbers=("locust_direction_supplement_figures.json",),
               subcommand="supplements"),
        Target("normative-mechanistic", "notebooks/normative_mechanistic/figures.py",
               {"vonmises_navigation.pdf": "vonmises_navigation.pdf"},
               numbers=("vonmises_navigation.json",)),
        Target("bear-activity", "notebooks/bear_activity/figures.py",
               {"black_bear_activity.pdf": "black_bear_activity.pdf"},
               numbers=("black_bear_activity.json",)),
        Target("example-figures", "paper_figures/example_figures.py",
               {n: n for n in ("vonmises_gaussian.pdf", "link-functions-and-gradients.pdf")},
               numbers=("paper_example_figures.json",)),
        # schematic von Mises curves with stated parameters, no data or fits
        Target("interpretation-cartoons", "website/diagrams/draw_goal_probability.py",
               {n: n for n in ("interpretation_cartoons.pdf", "interpretation_cartoons.png")},
               numbers=("interpretation_cartoons.json",)),
        # exact formulas and a seeded simulation, no data or fits
        Target("kappa-reference", "paper_figures/kappa_reference.py",
               {n: n for n in ("kappa_reference_points.pdf", "kappa_reference_points.png")},
               numbers=("kappa_reference_points.json",)),
        # downloads the headings, which this repository does not hold
        Target("sandhopper", "paper_figures/sandhopper/figure.py",
               {n: n for n in ("sandhopper_consistency.pdf", "sandhopper_consistency.png")}),
    ]
    assert tuple(t.name for t in out) == TARGET_NAMES
    out = [t for t in out if want(t.name)]
    if not prepare:
        return out
    # inputs the driver pins itself; prepared only for the targets that run
    for t in out:
        if t.name == "zebra-group-escape":
            # the figure builds its step table from every zebra
            # observation, more than the script's --download pins, so it
            # reads the same pinned unwrap-data checkout as the locust
            # figure (its INPUT_HASHES all match there and are checked)
            checkout = locust_decision_checkout(cache, offline) / "unwrap-data"
            t.extra_args = t.extra_args + ["--data-root", str(checkout),
                             "--group-fit-dir", str(zebra_group_fits(cache, offline)),
                             "--before-after-fit", str(zebra_before_after_fit(cache, offline))]
        elif t.name in ("locust-decision", "locust-decision-supplements"):
            t.env["UNWRAP_DATA_ROOT"] = str(locust_decision_checkout(cache, offline))
        elif t.name == "bear-activity":
            t.extra_args = t.extra_args + ["--data-root", str(bear_inputs(cache, offline))]
        elif t.name in ("locust-marching-supplements",
                        "beetle-light-pollution-supplements", "heading-autocorrelation",
                        "heading-autocorrelation-step-length"):
            checkout = locust_decision_checkout(cache, offline) / "unwrap-data"
            t.extra_args = t.extra_args + ["--data-root", str(checkout)]
        elif t.name == "zebra-group-escape-supplements":
            checkout = locust_decision_checkout(cache, offline) / "unwrap-data"
            t.extra_args = t.extra_args + ["--data-root", str(checkout),
                             "--zebra-fit-dir", str(zebra_group_fits(cache, offline))]
        elif t.name == "simulation-recovery":
            t.extra_args = t.extra_args + ["--runs", str(simulation_runs(cache))]
        elif t.name == "simulation-scenarios":
            runs = simulation_runs(cache, SCENARIO_RUNS,
                                   ("first", "first/locust_directions", "refit_1", "refit_2"))
            t.extra_args = t.extra_args + ["--runs", str(runs / "first"), "--refits",
                                           str(runs / "refit_1"), str(runs / "refit_2")]
    return out


def run_target(t: Target, raw: Path, font_dir: Path | None, log_dir: Path) -> dict:
    export = raw / t.name
    if export.exists():
        shutil.rmtree(export)
    export.mkdir(parents=True)
    cmd = [sys.executable, str(REPO / t.script), *([t.subcommand] if t.subcommand else []),
           "--output-dir", str(export), *t.extra_args]
    if t.snapshot_to_export:
        cmd += ["--snapshot-dir", str(export)]
    if font_dir and t.font_dir_flag:
        cmd += ["--font-dir", str(font_dir)]
    # SOURCE_DATE_EPOCH fixes the dates matplotlib writes into PDF and SVG
    # metadata, so a rerun gives byte-identical files
    env = {**os.environ, "MPLBACKEND": "Agg", "SOURCE_DATE_EPOCH": SOURCE_DATE_EPOCH,
           **t.env}
    print(f"[{t.name}] {' '.join(cmd)}", flush=True)
    start = time.monotonic()
    log = log_dir / f"{t.name}.log"
    with open(log, "w") as fh:
        proc = subprocess.run(cmd, cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT)
    seconds = round(time.monotonic() - start, 1)
    if proc.returncode:
        tail = "".join(log.read_text(errors="replace").splitlines(True)[-30:])
        raise ReproductionError(f"[{t.name}] exited {proc.returncode} after {seconds}s; "
                                f"log {log}:\n{tail}")
    missing = [n for n in (*t.figures, *t.numbers) if not (export / n).is_file()]
    if missing:
        raise ReproductionError(f"[{t.name}] did not write {missing} to {export}")
    print(f"[{t.name}] done in {seconds}s", flush=True)
    return {"command": [str(Path(c).relative_to(REPO)) if c.startswith(str(REPO)) else c
                        for c in cmd[1:]],
            "env": t.env, "seconds": seconds}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, default=REPO / "build" / "paper",
                        help="output directory (default: build/paper)")
    parser.add_argument("--cache", type=Path, default=REPO / ".cache" / "paper",
                        help="where pinned inputs fetched by this driver are kept")
    parser.add_argument("--paper-repo", type=Path,
                        help="manuscript repository checkout: copy the figures into its "
                             "figures/ and record which ones changed")
    parser.add_argument("--font-dir", type=Path,
                        help="directory with licensed Arial regular/bold .ttf files")
    parser.add_argument("--only", nargs="+", metavar="NAME",
                        help="run only these figures (see --list)")
    parser.add_argument("--offline", action="store_true",
                        help="use only inputs already on disk; never download")
    parser.add_argument("--list", action="store_true", help="list the figures and exit")
    args = parser.parse_args(argv)

    if args.list:
        print("\n".join(TARGET_NAMES))
        return 0

    only = set(args.only) if args.only else None
    if only and not only <= set(TARGET_NAMES):
        raise ReproductionError(f"unknown figure in --only: {sorted(only - set(TARGET_NAMES))}; "
                                "see --list")
    plan = targets(args.cache, args.offline, only)

    out = args.out.resolve()
    raw, figures, numbers, logs = (out / d for d in ("raw", "figures", "numbers", "logs"))
    for d in (raw, figures, numbers, logs):
        d.mkdir(parents=True, exist_ok=True)

    paper_figures = None
    if args.paper_repo:
        paper_figures = args.paper_repo.resolve() / "figures"
        if not paper_figures.is_dir():
            raise ReproductionError(f"{paper_figures} is not a directory")
        # every figure the manuscript includes must have a source here, so a
        # newly added figure cannot silently fall outside the reproduction
        missing = unaccounted_figures(args.paper_repo.resolve(),
                                      targets(args.cache, True, None, prepare=False))
        if missing:
            raise ReproductionError(
                "the manuscript includes figures this driver does not account for "
                f"(add a target, STATIC_ARTWORK or NOT_REPRODUCED entry): {missing}")

    manifest = {
        "code_repository": "jgraving/unwrap",
        "code_revision": pinned.code_revision(REPO),
        "code_dirty": pinned.code_changed(REPO, untracked=False),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "driver_pins": {"locust_decision": LOCUST_DECISION_PIN,
                        "simulation_runs_sha256": sha256(SIMULATION_RUNS),
                        "scenario_runs_sha256": [sha256(a) for a in SCENARIO_RUNS]},
        "static_artwork": STATIC_ARTWORK,
        "not_reproduced": NOT_REPRODUCED,
        "figures": {},
    }
    failures = []
    for t in plan:
        try:
            entry = run_target(t, raw, args.font_dir, logs)
        except ReproductionError as exc:
            print(exc, file=sys.stderr, flush=True)
            failures.append(t.name)
            manifest["figures"][t.name] = {"error": str(exc).splitlines()[0]}
            continue
        # check every PDF before copying anything, so a figure with a
        # non-Arial font fails on its own and never reaches the paper repo
        try:
            entry["pdf_fonts"] = {dst: check_pdf_fonts(raw / t.name / src, also=t.other_fonts)
                                  for src, dst in t.figures.items()
                                  if src.endswith(".pdf")}
        except ValueError as exc:
            print(f"[{t.name}] {exc}", file=sys.stderr, flush=True)
            failures.append(t.name)
            manifest["figures"][t.name] = {"error": str(exc), "seconds": entry["seconds"]}
            continue
        entry["outputs"] = {}
        for src, dst in t.figures.items():
            path = raw / t.name / src
            shutil.copy2(path, figures / dst)
            record = {"sha256": sha256(path)}
            if paper_figures is not None:
                committed = paper_figures / dst
                record["matches_paper_repo"] = (committed.is_file()
                                                and sha256(committed) == record["sha256"])
                shutil.copy2(path, committed)
            entry["outputs"][dst] = record
        for n in t.numbers:
            name = t.name + Path(n).suffix if len(t.numbers) == 1 else f"{t.name}-{n}"
            shutil.copy2(raw / t.name / n, numbers / name)
        manifest["figures"][t.name] = entry

    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nwrote {out / 'manifest.json'}")
    for name, entry in manifest["figures"].items():
        if "error" in entry:
            print(f"  FAILED  {name}: {entry['error']}")
            continue
        for dst, rec in entry["outputs"].items():
            same = rec.get("matches_paper_repo")
            flag = "" if same is None else ("  (unchanged)" if same else "  (CHANGED)")
            print(f"  {name:22s} {dst}{flag}")
    print("\nstatic artwork (no code; kept as is in the paper repository):")
    for name in STATIC_ARTWORK:
        print(f"  {name}")
    if NOT_REPRODUCED:
        print("not reproduced here:")
        for name, why in NOT_REPRODUCED.items():
            print(f"  {name}: {why}")
    if failures:
        print(f"\n{len(failures)} figure(s) failed: {', '.join(failures)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ReproductionError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
