"""The bat notebook loads its pinned fits unless the fit cache is turned on."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))


@pytest.fixture
def fit():
    pytest.importorskip("bambi")
    from bat_homing import fit
    return fit


def _no_sampling():
    raise AssertionError("sampled instead of loading the pinned fit")


def test_pinned_fit_is_the_default(fit, monkeypatch):
    monkeypatch.delenv("UNWRAP_PY_FIT_CACHE", raising=False)
    monkeypatch.setattr(fit, "load_pinned", lambda name, *, meta, data, label: (name, meta, data))
    assert fit._load_or_fit("bats_vm_h2", _no_sampling, meta={"seed": 1}, data="rows",
                            pick=None, label="fit") == ("bats_vm_h2", {"seed": 1}, "rows")


def test_fit_cache_replaces_the_pinned_fit(fit, monkeypatch):
    monkeypatch.setenv("UNWRAP_PY_FIT_CACHE", "1")
    monkeypatch.setattr(fit, "load_pinned", lambda *args, **kwargs: _no_sampling())
    monkeypatch.setattr(fit.fit_cache, "load_or_fit", lambda name, fit_fn, **kwargs: fit_fn())
    assert fit._load_or_fit("bats_vm_h2", lambda: "sampled", meta={}, data=None,
                            pick=None, label="fit") == "sampled"


def test_both_fits_are_pinned_with_their_input_rows(fit):
    from bat_homing.figure_core import INPUT_HASHES

    for name in ("bats_vm_h2", "bats_vmu_h2"):
        for suffix in ("nc", "meta.json", "rows.json.gz"):
            assert f"fit_cache/{name}.{suffix}" in INPUT_HASHES
    for suffix in ("nc", "meta.json", "rows.json.gz"):
        assert len(fit.BAMBI_FIT_HASHES[f"fit_cache/bats_vmu_bambi.{suffix}"]) == 64
