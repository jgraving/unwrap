"""Cheap checks of tools/reproduce_paper.py and unwrap.plots.export.stabilize_pdf.

They read the driver's target table and never run a figure script.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module  # dataclasses look the module up by name
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def driver():
    return _load(ROOT / "tools" / "reproduce_paper.py", "reproduce_paper")


@pytest.fixture(scope="module")
def plan(driver, tmp_path_factory, monkeypatch_module):
    # the pinned-input helpers would download or check files: stub them
    cache = tmp_path_factory.mktemp("cache")
    monkeypatch_module.setattr(driver, "locust_decision_checkout",
                               lambda c, o: cache / "checkout")
    monkeypatch_module.setattr(driver, "zebra_group_fits", lambda c, o: cache / "fits")
    monkeypatch_module.setattr(driver, "zebra_before_after_fit", lambda c, o: cache / "ba.nc")
    monkeypatch_module.setattr(driver, "bear_inputs", lambda c, o: cache / "model-fits")
    monkeypatch_module.setattr(driver, "simulation_runs", lambda c, *a: cache / "runs")
    return driver.targets(cache, offline=True, only=None)


@pytest.fixture(scope="module")
def monkeypatch_module():
    mp = pytest.MonkeyPatch()
    yield mp
    mp.undo()


def test_targets_match_names_and_scripts_exist(driver, plan):
    assert tuple(t.name for t in plan) == driver.TARGET_NAMES
    for t in plan:
        assert (driver.REPO / t.script).is_file(), t.script


def test_subcommands_are_ones_the_script_accepts(driver, plan):
    for t in plan:
        if t.subcommand:
            accepted = driver.module_constants(driver.REPO / t.script,
                                               "SUBCOMMANDS")["SUBCOMMANDS"]
            assert t.subcommand in accepted, (t.name, t.subcommand)


def test_each_paper_file_has_one_source(driver, plan):
    paper_files = [dst for t in plan for dst in t.figures.values()]
    assert len(paper_files) == len(set(paper_files))
    elsewhere = set(driver.STATIC_ARTWORK) | set(driver.NOT_REPRODUCED)
    assert not elsewhere & set(paper_files)


def test_only_rejects_unknown_names(driver):
    with pytest.raises(driver.ReproductionError):
        driver.main(["--only", "no-such-figure"])


def test_stabilize_pdf_removes_write_time_bytes(tmp_path):
    pymupdf = pytest.importorskip("pymupdf")
    from unwrap.plots.export import stabilize_pdf

    paths = []
    for i, date in enumerate(("D:20260101000000Z", "D:20261212120000Z")):
        doc = pymupdf.open()
        doc.new_page().insert_text((72, 72), "same content")
        doc.set_metadata({"creationDate": date, "modDate": date})
        path = tmp_path / f"{i}.pdf"
        doc.save(path)  # MuPDF writes a fresh /ID each time
        doc.close()
        paths.append(stabilize_pdf(path))
    assert paths[0].read_bytes() == paths[1].read_bytes()


def _git(*args, cwd):
    import subprocess
    return subprocess.run(["git", *args], cwd=cwd, check=True, text=True,
                          capture_output=True).stdout.strip()


def test_offline_finds_checkout_cached_before_the_rename(tmp_path, monkeypatch):
    """A checkout cached under the pre-rename folder is used offline, with
    the same revision and hash checks, and nothing is downloaded."""
    fresh = _load(ROOT / "tools" / "reproduce_paper.py", "reproduce_paper_checkout")
    cache = tmp_path / "cache"
    origin = tmp_path / "origin"
    (origin / "fit_cache").mkdir(parents=True)
    fit = origin / "fit_cache" / "fit.nc"
    fit.write_bytes(b"pinned fit")
    _git("init", "-q", cwd=origin)
    _git("add", ".", cwd=origin)
    _git("-c", "user.name=t", "-c", "user.email=t@example.com", "commit", "-qm", "pin", cwd=origin)
    revision = _git("rev-parse", "HEAD", cwd=origin)
    checkout = cache / "locust-direction" / revision / "unwrap-data"
    checkout.parent.mkdir(parents=True)
    _git("clone", "-q", str(origin), str(checkout), cwd=tmp_path)
    pin = {"revision": revision, "sha256": {"fit_cache/fit.nc": fresh.sha256(fit)}}
    monkeypatch.setattr(fresh, "LOCUST_DECISION_PIN", pin)

    assert fresh.locust_decision_checkout(cache, offline=True) == checkout.parent

    (checkout / "fit_cache" / "fit.nc").write_bytes(b"changed")
    with pytest.raises(fresh.ReproductionError, match="local changes"):
        fresh.locust_decision_checkout(cache, offline=True)


def test_paper_figure_files_skip_comments(driver, tmp_path):
    (tmp_path / "paper.tex").write_text(
        "\\includegraphics[width=\\linewidth]{figures/a.pdf}\n"
        "% \\includegraphics{figures/commented.pdf}\n"
        "text 50\\% then \\includegraphics{figures/b.png} % trailing\n"
        "\\includegraphics{other/c.pdf}\n")
    assert driver.paper_figure_files(tmp_path) == {"a.pdf", "b.png"}


def test_unaccounted_figures(driver, tmp_path):
    plan = driver.targets(tmp_path, offline=True, only=None, prepare=False)
    (tmp_path / "paper.tex").write_text(
        "\\includegraphics{figures/BeetlesModel.pdf}\n"
        "\\includegraphics{figures/locust_vr_schematic.pdf}\n"
        "\\includegraphics{figures/kappa_reference_points.pdf}\n"
        "\\includegraphics{figures/new_figure.pdf}\n")
    assert driver.unaccounted_figures(tmp_path, plan) == ["new_figure.pdf"]


def test_new_checkout_is_sparse_and_gets_the_pinned_fits(tmp_path, monkeypatch):
    """A new checkout leaves out fit_cache/, the pinned fits are fetched into
    it, and they are not reported as local changes."""
    fresh = _load(ROOT / "tools" / "reproduce_paper.py", "reproduce_paper_sparse")
    origin = tmp_path / "origin"
    (origin / "fit_cache").mkdir(parents=True)
    (origin / "directional").mkdir()
    (origin / "fit_cache" / "fit.nc").write_bytes(b"pinned fit")
    (origin / "directional" / "a.csv").write_text("x\n1\n")
    _git("init", "-q", cwd=origin)
    _git("config", "uploadpack.allowFilter", "true", cwd=origin)
    _git("config", "uploadpack.allowAnySHA1InWant", "true", cwd=origin)
    _git("add", ".", cwd=origin)
    _git("-c", "user.name=t", "-c", "user.email=t@example.com", "commit", "-qm", "pin", cwd=origin)
    revision = _git("rev-parse", "HEAD", cwd=origin)
    digest = fresh.sha256(origin / "fit_cache" / "fit.nc")
    monkeypatch.setattr(fresh, "LOCUST_DECISION_PIN",
                        {"revision": revision, "sha256": {"fit_cache/fit.nc": digest}})
    monkeypatch.setattr(fresh, "DATA_REPO", "unused")
    real_run = fresh.subprocess.run

    def run(cmd, *args, **kwargs):
        cmd = [f"file://{origin}" if str(c).endswith("unused.git") else c for c in cmd]
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(fresh.subprocess, "run", run)
    fetched = {}

    def fake_fetch(root, hashes, revision, *, download=False, **kwargs):
        fetched.update(hashes)
        for relative in hashes:
            (Path(root) / relative).parent.mkdir(parents=True, exist_ok=True)
            (Path(root) / relative).write_bytes(b"pinned fit" if relative == "fit_cache/fit.nc"
                                                else b"other")
        return Path(root)

    monkeypatch.setattr(fresh.pinned, "fetch", fake_fetch)
    monkeypatch.setattr(fresh, "pinned_fit_hashes",
                        lambda: {"fit_cache/fit.nc": digest, "fit_cache/other.nc": "0" * 64})
    cache = tmp_path / "cache"
    data_root = fresh.locust_decision_checkout(cache, offline=False)
    checkout = data_root / "unwrap-data"
    assert (checkout / "directional" / "a.csv").exists()
    assert set(fetched) == {"fit_cache/fit.nc", "fit_cache/other.nc"}
    assert fresh.locust_decision_checkout(cache, offline=True) == data_root
    (checkout / "directional" / "a.csv").write_text("changed\n")
    with pytest.raises(fresh.ReproductionError, match="local changes"):
        fresh.locust_decision_checkout(cache, offline=True)


def test_pinned_fit_hashes_reads_the_scripts(driver):
    hashes = driver.pinned_fit_hashes()
    assert set(driver.LOCUST_DECISION_PIN["sha256"]) <= set(hashes)
    assert all(k.startswith("fit_cache/") and len(v) == 64 for k, v in hashes.items())
    assert len(hashes) > 50
    # the bear fit is fetched by bear_inputs from its own revision
    assert "fit_cache/periodic_black_bear_fit.nc" not in hashes


def test_bear_activity_gets_its_own_pinned_fit_dir(tmp_path, monkeypatch):
    """bear-activity reads its fit from a plain directory fetched at its own
    pinned revision, not the locust-decision checkout."""
    driver = _load(ROOT / "tools" / "reproduce_paper.py", "reproduce_paper_bear_activity")
    calls = []

    def fake_fetch(root, hashes, revision, *, download=False, **kwargs):
        calls.append((Path(root), dict(hashes), revision, download))
        return Path(root)

    monkeypatch.setattr(driver.pinned, "fetch", fake_fetch)
    const = driver.module_constants(driver.NB / "bear_activity" / "figures.py",
                                    "BEAR_FITS_REVISION", "BEAR_FIT_SHA256",
                                    "BEAR_DATA_REVISION", "BEAR_DATA_SHA256")
    root = driver.bear_inputs(tmp_path, offline=False)
    assert root == tmp_path / "bear-activity"
    assert calls == [(root, const["BEAR_FIT_SHA256"], const["BEAR_FITS_REVISION"], True),
                     (root, const["BEAR_DATA_SHA256"], const["BEAR_DATA_REVISION"], True)]
    driver.bear_inputs(tmp_path, offline=True)
    assert calls[-1][3] is False


def test_committed_figures_pass_the_font_check(driver, plan):
    """The committed exports of the figures with their own rule or target:
    the graphical abstract shows code, the locust supplement does not."""
    import shutil

    if shutil.which("pdffonts") is None:
        pytest.importorskip("pymupdf")
    by_name = {t.name: t for t in plan}
    for name, path in (("graphical-abstract", "paper_figures/graphical_abstract/graphical_abstract.pdf"),
                       ("locust-marching-model-comparison",
                        "locust_marching/model_comparison/locust_model_comparison.pdf")):
        t = by_name[name]
        assert Path(path).name in t.figures
        assert driver.check_pdf_fonts(ROOT / "assets" / path, also=t.other_fonts)
    assert [t.name for t in plan if t.other_fonts] == ["graphical-abstract"]
