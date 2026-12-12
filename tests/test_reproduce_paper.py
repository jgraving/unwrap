"""Cheap checks of tools/reproduce_paper.py and notebooks/stable_pdf.py.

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
    monkeypatch_module.setattr(driver, "locust_decision_making_checkout",
                               lambda c, o: cache / "checkout")
    monkeypatch_module.setattr(driver, "zebra_group_fits", lambda c, o: cache / "fits")
    monkeypatch_module.setattr(driver, "simulation_runs", lambda c: cache / "runs")
    return driver.targets(cache, offline=True, only=None)


@pytest.fixture(scope="module")
def monkeypatch_module():
    mp = pytest.MonkeyPatch()
    yield mp
    mp.undo()


def test_targets_match_names_and_scripts_exist(driver, plan):
    assert tuple(t.name for t in plan) == driver.TARGET_NAMES
    for t in plan:
        assert (driver.NB / t.script).is_file(), t.script


def test_subcommands_are_ones_the_script_accepts(driver, plan):
    for t in plan:
        if t.subcommand:
            accepted = driver.module_constants(driver.NB / t.script,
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
    sys.path.insert(0, str(ROOT / "notebooks"))
    try:
        from stable_pdf import stabilize_pdf
    finally:
        sys.path.remove(str(ROOT / "notebooks"))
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
