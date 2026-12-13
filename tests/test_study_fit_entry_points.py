"""The study fit modules' loading rules, checked without sampling.

Stand-in models and fixtures replace the real fits: the tests cover which
data a pinned or cached fit is checked against and how the refit CLIs
choose the development cache.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("bambi")
pytest.importorskip("joblib")  # the locust preprocessing; not in the minimum install

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))

from unwrap import fit_cache  # noqa: E402
from locust_alignment import fit as alignment_fit  # noqa: E402


def _table(n=6, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({"animal_id": pd.Categorical(np.arange(n) % 3),
                         "y": rng.uniform(-np.pi, np.pi, n),
                         "t_density": rng.uniform(-1, 1, n),
                         "t_order": rng.uniform(-1, 1, n)})


class StandIn:
    """A model with Bambi's ``data``/``fit``/``backend`` surface that counts fits."""

    def __init__(self, data):
        self.data, self.backend, self.fits = data, object(), 0

    def fit(self, **kwargs):
        import xarray
        self.fits += 1
        post = xarray.Dataset({"Intercept": (("chain", "draw"), np.full((1, 2), float(self.fits)))},
                              coords={"chain": [0], "draw": [0, 1]})
        return xarray.DataTree(children={"posterior": xarray.DataTree(name="posterior", dataset=post)})


# --- locust alignment ---------------------------------------------------

def test_alignment_dry_run_lets_the_loader_resolve_the_checkout(monkeypatch):
    seen = []

    def loader(data_root=None):
        seen.append(data_root)
        raise RuntimeError("stop before preprocessing")

    monkeypatch.setattr(alignment_fit, "load_locust_alignment", loader)
    for argv, expected in ((["--dry-run"], None),
                           (["--dry-run", "--data-root", "/data"], "/data")):
        with pytest.raises(RuntimeError, match="stop before"):
            alignment_fit.main(argv)
        assert seen.pop() == expected
    with pytest.raises(RuntimeError, match="stop before"):
        alignment_fit.load_steps()
    assert seen.pop() is None


def test_alignment_pinned_fit_rejects_changed_inputs(monkeypatch):
    table = _table()
    monkeypatch.setitem(alignment_fit.PIN_DATA_SHA256, "toy",
                        fit_cache.data_fingerprint(table[alignment_fit.FIT_COLUMNS]))
    reached = []
    monkeypatch.setattr(alignment_fit.pinned, "fetch", lambda *a, **k: reached.append(1))
    monkeypatch.setattr(alignment_fit.fit_cache, "load_snapshot", lambda *a, **k: "idata")

    changed = table.copy()
    changed.loc[0, "y"] += 0.1  # one heading, same shape
    with pytest.raises(ValueError, match="differ from the data the pinned fit"):
        alignment_fit.load_pinned("toy", meta={}, data=changed[alignment_fit.FIT_COLUMNS],
                                  root="/nowhere")
    with pytest.raises(ValueError, match="pass the model's input data"):
        alignment_fit.load_pinned("toy", meta={}, root="/nowhere")
    assert not reached  # rejected before any download

    assert alignment_fit.load_pinned("toy", meta={}, data=table[alignment_fit.FIT_COLUMNS],
                                     root="/nowhere") == "idata"


def test_alignment_development_cache_refits_changed_inputs(monkeypatch, tmp_path):
    pytest.importorskip("h5netcdf")  # the cache writes NetCDF snapshots
    monkeypatch.setenv(fit_cache.ENV_ENABLE, "1")
    monkeypatch.setenv(fit_cache.ENV_DIR, str(tmp_path))
    table = _table()
    first = StandIn(table)
    alignment_fit.load_or_fit_final(first)
    alignment_fit.load_or_fit_final(StandIn(table))  # same inputs: cached
    changed = table.copy()
    changed.loc[0, "y"] += 0.1
    again = StandIn(changed)
    alignment_fit.load_or_fit_final(again)
    assert (first.fits, again.fits) == (1, 1)


@pytest.mark.parametrize("value", ["0", "false"])
def test_refit_rejects_disabled_cache(monkeypatch, value):
    monkeypatch.setenv(fit_cache.ENV_ENABLE, value)
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        fit_cache.enable_for_refit()


def test_refit_enables_cache(monkeypatch):
    monkeypatch.delenv(fit_cache.ENV_ENABLE, raising=False)
    fit_cache.enable_for_refit()
    assert fit_cache.enabled()


def test_alignment_refit_cli_rejects_disabled_cache_before_loading(monkeypatch):
    monkeypatch.setenv(fit_cache.ENV_ENABLE, "0")
    monkeypatch.setattr(alignment_fit, "load_locust_alignment",
                        lambda data_root=None: pytest.fail("loaded data"))
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        alignment_fit.main([])


def test_decision_refit_cli_rejects_disabled_cache_before_loading(monkeypatch):
    decision_fit = pytest.importorskip("locust_decision.fit")

    monkeypatch.setenv(fit_cache.ENV_ENABLE, "0")
    monkeypatch.setattr(decision_fit, "load_steps", lambda *a, **k: pytest.fail("loaded data"))
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        decision_fit.main([])
