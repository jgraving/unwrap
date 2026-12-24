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

from unwrap import fit_cache, pinned  # noqa: E402
from locust_marching import fit as alignment_fit  # noqa: E402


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


# --- locust marching ---------------------------------------------------

def test_alignment_dry_run_lets_the_loader_resolve_the_checkout(monkeypatch):
    seen = []

    def loader(data_root=None):
        seen.append(data_root)
        raise RuntimeError("stop before preprocessing")

    monkeypatch.setattr(alignment_fit, "load_locust_marching", loader)
    for argv, expected in ((["--dry-run"], None),
                           (["--dry-run", "--data-root", "/data"], "/data")):
        with pytest.raises(RuntimeError, match="stop before"):
            alignment_fit.main(argv)
        assert seen.pop() == expected
    with pytest.raises(RuntimeError, match="stop before"):
        alignment_fit.load_steps()
    assert seen.pop() is None


def _pin_rows(module, table, root, monkeypatch):
    """Store ``table``'s rows under ``root`` and pin them in ``module``."""
    path = fit_cache.write_data_rows(table, root / "fit_cache")
    relative = pinned.rows_relpath(fit_cache.data_fingerprint(table))
    monkeypatch.setattr(module, "PIN_ROWS_SHA256", {relative: pinned.sha256(path)})
    monkeypatch.setattr(module, "ROWS_REVISION", "rows-revision")


def _record_snapshot_fetches(module, monkeypatch):
    """Let row fetches check the local file; record snapshot fetches."""
    reached = []
    real_fetch = pinned.fetch

    def fetch(root, hashes, revision, **kwargs):
        if all("/data_rows/" in k for k in hashes):
            return real_fetch(root, hashes, revision)
        reached.append(sorted(hashes))
    monkeypatch.setattr(module.pinned, "fetch", fetch)
    return reached


def test_alignment_pinned_fit_rejects_changed_inputs(monkeypatch, tmp_path):
    table = _table()[alignment_fit.FIT_COLUMNS]
    monkeypatch.setitem(alignment_fit.PIN_DATA_SHA256, "toy", fit_cache.data_fingerprint(table))
    monkeypatch.setitem(alignment_fit.PIN_SHA256, "fit_cache/toy.nc", "0" * 64)
    _pin_rows(alignment_fit, table, tmp_path, monkeypatch)
    reached = _record_snapshot_fetches(alignment_fit, monkeypatch)
    monkeypatch.setattr(alignment_fit.fit_cache, "load_snapshot", lambda *a, **k: "idata")

    changed = table.copy()
    changed.loc[0, "y"] += 0.1  # one heading, same shape
    swapped = table.copy()
    swapped["y"] = table["y"].to_numpy()[[1, 0, 2, 3, 4, 5]]  # two animals' headings swapped
    for other in (changed, swapped):
        with pytest.raises(ValueError, match="differ from the data the pinned fit"):
            alignment_fit.load_pinned("toy", meta={}, data=other, root=tmp_path)
    with pytest.raises(ValueError, match="pass the model's input data"):
        alignment_fit.load_pinned("toy", meta={}, root=tmp_path)
    assert not reached  # rejected before the snapshot is fetched

    assert alignment_fit.load_pinned("toy", meta={}, data=table, root=tmp_path) == "idata"

    # last-bit drift in the headings (another CPU or NumPy build) still loads
    drifted = table.assign(y=np.nextafter(table["y"].to_numpy(), np.inf))
    assert alignment_fit.load_pinned("toy", meta={}, data=drifted, root=tmp_path) == "idata"


def test_alignment_pins_every_fit_it_loads():
    names = {alignment_fit.MEAN_DIRECTION, alignment_fit.INDIVIDUAL_DIRECTION,
             alignment_fit.INDIVIDUAL_DIRECTION_BY_ORDER}
    names |= {alignment_fit.direction_agreement_name(rhs, integrate)
              for _, rhs in alignment_fit.models.MODELS for integrate in (True, False)}
    assert names <= set(alignment_fit.PIN_DATA_SHA256)
    for sha in set(alignment_fit.PIN_DATA_SHA256.values()):
        assert pinned.rows_relpath(sha) in alignment_fit.PIN_ROWS_SHA256
    for name in names:
        assert any(k.startswith(f"fit_cache/{name}.") for k in alignment_fit.PIN_SHA256), name


def test_alignment_development_cache_refits_changed_inputs(monkeypatch, tmp_path):
    pytest.importorskip("h5netcdf")  # the cache writes NetCDF snapshots
    monkeypatch.setenv(fit_cache.ENV_ENABLE, "1")
    monkeypatch.setenv(fit_cache.ENV_DIR, str(tmp_path))
    table = _table()

    def load(df):
        stand_in = StandIn(df)
        alignment_fit.load_or_fit("toy", stand_in.fit, meta={"seed": 1},
                                  data=df[alignment_fit.FIT_COLUMNS])
        return stand_in

    first = load(table)
    same = load(table)  # same inputs: cached
    changed = table.copy()
    changed.loc[0, "y"] += 0.1
    again = load(changed)
    assert (first.fits, same.fits, again.fits) == (1, 0, 1)


@pytest.mark.parametrize("value", ["0", "false"])
def test_refit_rejects_disabled_cache(monkeypatch, value):
    monkeypatch.setenv(fit_cache.ENV_ENABLE, value)
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        fit_cache.enable_for_refit()


def test_refit_enables_cache(monkeypatch):
    monkeypatch.delenv(fit_cache.ENV_ENABLE, raising=False)
    fit_cache.enable_for_refit()
    assert fit_cache.enabled()


# --- beetle light pollution -----------------------------------------------

from beetle_light_pollution import fit as beetle_fit  # noqa: E402


def _beetle_table(seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({"HeadingRadians": rng.uniform(-np.pi, np.pi, 20),
                         "Light": np.tile([0, 1], 10),
                         "Individual": pd.Categorical(np.repeat(np.arange(1, 11), 2))})


@pytest.mark.parametrize("loader,name", [("load_or_fit_treatment", beetle_fit.TREATMENT),
                                         ("load_or_fit_baseline", "beetles_baseline_fit")])
def test_beetle_pinned_fit_rejects_one_changed_heading(monkeypatch, loader, name):
    table = _beetle_table()
    columns = (beetle_fit.TREATMENT_COLUMNS if name == beetle_fit.TREATMENT
               else beetle_fit.BASELINE_COLUMNS)
    monkeypatch.setitem(beetle_fit.PIN_DATA_SHA256, name,
                        fit_cache.data_fingerprint(table[columns]))
    monkeypatch.delenv(fit_cache.ENV_ENABLE, raising=False)
    monkeypatch.setattr(beetle_fit, "pinned_root", lambda: Path("/nowhere"))
    monkeypatch.setattr(beetle_fit.pinned, "fetch", lambda *a, **k: None)
    monkeypatch.setattr(beetle_fit.fit_cache, "load_snapshot", lambda *a, **k: "idata")

    assert getattr(beetle_fit, loader)(StandIn(table)) == "idata"
    changed = table.copy()
    changed.loc[3, "HeadingRadians"] += 0.1  # same individuals, seed and shape
    model = StandIn(changed)
    with pytest.raises(ValueError, match="differ from the data the pinned fit"):
        getattr(beetle_fit, loader)(model)
    assert model.fits == 0


def test_beetle_development_cache_refits_changed_inputs(monkeypatch, tmp_path):
    pytest.importorskip("h5netcdf")  # the cache writes NetCDF snapshots
    monkeypatch.setenv(fit_cache.ENV_ENABLE, "1")
    monkeypatch.setenv(fit_cache.ENV_DIR, str(tmp_path))
    table = _beetle_table()
    first, same = StandIn(table), StandIn(table)
    beetle_fit.load_or_fit_treatment(first)
    beetle_fit.load_or_fit_treatment(same)
    changed = table.copy()
    changed.loc[3, "HeadingRadians"] += 0.1
    again = StandIn(changed)
    beetle_fit.load_or_fit_treatment(again)
    assert (first.fits, same.fits, again.fits) == (1, 0, 1)


def test_beetle_refit_cli_rejects_disabled_cache(monkeypatch):
    monkeypatch.setenv(fit_cache.ENV_ENABLE, "0")
    monkeypatch.setattr(beetle_fit.data, "load_beetle_model_table",
                        lambda data_root=None: pytest.fail("loaded data"))
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        beetle_fit.main(["--only", "baseline"])


def test_alignment_refit_cli_rejects_disabled_cache_before_loading(monkeypatch):
    monkeypatch.setenv(fit_cache.ENV_ENABLE, "0")
    monkeypatch.setattr(alignment_fit, "load_locust_marching",
                        lambda data_root=None: pytest.fail("loaded data"))
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        alignment_fit.main([])


# --- zebra group escape: the standalone composite -----------------------------

def _zebra_fixture(root):
    import hashlib
    files = {
        "zebra_bearings/spp_ids.csv":
            b"observation,track,species\nobservation066,observation066-0,gz\n"
            b"observation088,observation088-5,gz\n",
        "zebra_bearings/scare_frames.csv": b"observation,frame\n",
        "zebra_bearings/postures/observation066-0.parquet": b"066 postures",
        "zebra_bearings/raw/observation066-0.parquet": b"066 bearings",
        "zebra_bearings/postures/observation088-5.parquet": b"088 postures",
        "zebra_bearings/raw/observation088-5.parquet": b"088 bearings",
    }
    for rel, content in files.items():
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).write_bytes(content)
    return {rel: hashlib.sha256(content).hexdigest() for rel, content in files.items()}


def test_zebra_composite_rejects_a_changed_066_track_before_summaries(monkeypatch, tmp_path):
    pytest.importorskip("cairosvg")
    zebra_figures = pytest.importorskip("zebra_group_escape.figures")

    hashes = _zebra_fixture(tmp_path)
    monkeypatch.setattr(zebra_figures, "ZEBRA_DATA_INPUTS", hashes)
    monkeypatch.setattr(zebra_figures, "resolve_fonts", lambda *a: {})
    monkeypatch.setattr(zebra_figures, "prepare_inputs", lambda root, download=False: Path(root))
    monkeypatch.setattr(zebra_figures, "check_assets", lambda: {})
    monkeypatch.setattr(zebra_figures, "build_context",
                        lambda *a, **k: pytest.fail("computed summaries"))
    assert zebra_figures.prepare_step_inputs(tmp_path) == dict(sorted(hashes.items()))

    (tmp_path / "zebra_bearings/raw/observation066-0.parquet").write_bytes(b"edited")
    with pytest.raises(ValueError, match="Checksum mismatch.*observation066-0"):
        zebra_figures.main_composite(["--data-root", str(tmp_path)])


def test_zebra_composite_rejects_an_unpinned_track(monkeypatch, tmp_path):
    zebra_figures = pytest.importorskip("zebra_group_escape.figures")

    hashes = _zebra_fixture(tmp_path)
    del hashes["zebra_bearings/raw/observation066-0.parquet"]
    monkeypatch.setattr(zebra_figures, "ZEBRA_DATA_INPUTS", hashes)
    with pytest.raises(ValueError, match="unpinned files"):
        zebra_figures.prepare_step_inputs(tmp_path)


def test_zebra_refit_cli_rejects_disabled_cache_before_loading(monkeypatch):
    zebra_fit = pytest.importorskip("zebra_group_escape.fit")

    monkeypatch.setenv(fit_cache.ENV_ENABLE, "0")
    monkeypatch.setattr(zebra_fit.data, "build_zebra_step_table",
                        lambda **k: pytest.fail("loaded data"))
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        zebra_fit.main([])


def test_decision_refit_cli_rejects_disabled_cache_before_loading(monkeypatch):
    decision_fit = pytest.importorskip("locust_decision.fit")

    monkeypatch.setenv(fit_cache.ENV_ENABLE, "0")
    monkeypatch.setattr(decision_fit, "load_steps", lambda *a, **k: pytest.fail("loaded data"))
    with pytest.raises(SystemExit, match="turns the fit cache off"):
        decision_fit.main([])


def test_zebra_pinned_fit_checks_the_step_table_rows(monkeypatch, tmp_path):
    zebra_fit = pytest.importorskip("zebra_group_escape.fit")

    table = pd.DataFrame({"Track": ["a-1", "a-1", "b-2"],
                          "Step": np.array([0, 1, 0]),
                          "RelHeading": [0.3, -1.2, 2.9]})
    monkeypatch.setattr(zebra_fit, "ZEBRA_STEP_TABLE_SHA256", fit_cache.data_fingerprint(table))
    _pin_rows(zebra_fit, table, tmp_path, monkeypatch)
    reached = _record_snapshot_fetches(zebra_fit, monkeypatch)
    monkeypatch.setattr(zebra_fit.fit_cache, "load_snapshot",
                        lambda *a, **k: "idata")
    name = zebra_fit.fit_name(next(iter(zebra_fit.models.MODELS)))

    changed = table.copy()
    changed.loc[1, "RelHeading"] += 1e-4
    relabelled = table.assign(Track=["b-2", "a-1", "a-1"])
    for other in (changed, relabelled):
        with pytest.raises(ValueError, match="differ from the data the pinned fit"):
            zebra_fit.load_pinned(name, meta={}, data=other, root=tmp_path)
    assert not reached  # rejected before the snapshot is fetched

    # last-bit drift in the bearings, and pandas 2's object text column, still load
    drifted = table.assign(RelHeading=np.nextafter(table["RelHeading"].to_numpy(), np.inf),
                           Track=table["Track"].astype(object))
    assert zebra_fit.load_pinned(name, meta={}, data=drifted, root=tmp_path) == "idata"


def test_correlated_steps_pinned_refit_checks_rows_against_its_meta(monkeypatch, tmp_path):
    cs_fit = pytest.importorskip("correlated_steps.fit")
    import json

    table = _table()[["animal_id", "y"]]
    name = "hac_toy"
    meta_path = tmp_path / "fit_cache" / f"{name}.meta.json"
    meta_path.parent.mkdir(parents=True)
    meta_path.write_text(json.dumps({"data_sha256": fit_cache.data_fingerprint(table)}))
    monkeypatch.setattr(cs_fit, "PIN_SHA256",
                        {f"fit_cache/{name}.meta.json": pinned.sha256(meta_path),
                         f"fit_cache/{name}.nc": "0" * 64})
    _pin_rows(cs_fit, table, tmp_path, monkeypatch)
    snapshot = []
    real_fetch = pinned.fetch

    def fetch(root, hashes, revision, **kwargs):
        if any(k.endswith(".nc") for k in hashes):
            snapshot.append(1)
            return None
        return real_fetch(root, hashes, revision)
    monkeypatch.setattr(cs_fit.pinned, "fetch", fetch)
    monkeypatch.setattr(cs_fit.fit_cache, "load_snapshot", lambda *a, **k: "idata")
    monkeypatch.setattr(cs_fit, "meta", lambda n: {})

    swapped = table.assign(y=table["y"].to_numpy()[[3, 4, 5, 0, 1, 2]])
    with pytest.raises(ValueError, match="differ from the data the pinned fit"):
        cs_fit.load_pinned(name, columns=swapped, root=tmp_path)
    assert not snapshot
    drifted = table.assign(y=np.nextafter(table["y"].to_numpy(), -np.inf))
    assert cs_fit.load_pinned(name, columns=drifted, root=tmp_path) == "idata"
    assert cs_fit.load_pinned(name, columns=table, root=tmp_path) == "idata"


# --- the shared checks ------------------------------------------------------

def test_load_fit_names_an_unpinned_fit(tmp_path):
    with pytest.raises(FileNotFoundError, match="toy is not a pinned fit"):
        pinned.load_fit("toy", root=tmp_path, meta={}, revision="r",
                        hashes={"fit_cache/toy_other.nc": "0" * 64})


def test_load_fit_checks_data_against_the_rows_saved_with_the_fit(monkeypatch, tmp_path):
    pytest.importorskip("h5netcdf")  # the cache writes NetCDF snapshots
    import arviz as az

    table = _table()
    monkeypatch.setenv("UNWRAP_PY_FIT_CACHE_DIR", str(tmp_path / "fit_cache"))
    fit_cache.save_snapshot("toy", az.from_dict({"posterior": {"mu0": np.zeros((2, 5))}}),
                            meta={"seed": 1}, data=table,
                            data_sha256=fit_cache.data_fingerprint(table))
    monkeypatch.setattr(pinned, "fetch", lambda root, *args, **kwargs: root)

    def load(data):
        return pinned.load_fit("toy", root=tmp_path, meta={"seed": 1}, revision="r",
                               hashes={"fit_cache/toy.nc": "0" * 64}, data=data,
                               saved_rows=True)

    drifted = table.assign(y=np.nextafter(table["y"].to_numpy(), np.inf))
    for data in (table, drifted):
        assert load(data).posterior["mu0"].shape == (2, 5)
    with pytest.raises(fit_cache.CacheMismatch, match="input data changed"):
        load(table.assign(y=table["y"] + 0.1))


def test_same_model_compares_what_bambi_prints():
    pinned.check_same_model("y ~ x", "y ~ x")
    with pytest.raises(ValueError, match="pinned fit toy was sampled from"):
        pinned.check_same_model("y ~ x", "y ~ 1", "toy")


def test_same_model_compares_pymc_graphs():
    import pymc as pm

    def build(sigma=1.0, name="mu", n=3):
        with pm.Model() as model:
            mu = pm.Normal(name, 0.0, sigma, shape=n)
            pm.Normal("y", mu.sum(), 1.0, observed=[0.1, 0.2])
        return model

    pinned.check_same_model(build(), build())
    for other, message in ((build(sigma=2.0), "log density differs"),
                           (build(name="nu"), "free_RVs differ"),
                           (build(n=2), "mu has shape")):
        with pytest.raises(ValueError, match=message):
            pinned.check_same_model(other, build())
