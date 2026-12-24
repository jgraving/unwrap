"""Round-trip and validation tests for the netCDF load-or-save fit cache
(issue #130, bats part).

``fit_cache`` itself only needs stdlib + xarray; the snapshot format is a
netCDF-4 file, so these tests skip when no netCDF-4 engine (h5netcdf or
netCDF4) is installed in the CI dependency set.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("xarray")
if not (importlib.util.find_spec("h5netcdf") or importlib.util.find_spec("netCDF4")):
    pytest.skip("no netCDF-4 save/load engine (h5netcdf or netCDF4) installed",
                allow_module_level=True)

from unwrap import fit_cache as fc  # noqa: E402


def test_notebooks_alias_is_the_package_module():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
    try:
        import fit_cache
    finally:
        sys.path.pop(0)
    assert fit_cache is fc


def _tiny_idata():
    """A minimal xarray InferenceData-shaped DataTree (all groups the
    bats snapshots carry, tiny draws, one string variable on purpose)."""
    import xarray

    rng = np.random.default_rng(0)
    post = xarray.Dataset(
        {
            "mu0": (("chain", "draw"), rng.normal(size=(2, 3))),
            "mu": (("chain", "draw", "mu_dim_0"),
                   rng.normal(size=(2, 3, 4))),
            "mu_treat": (("chain", "draw", "mu_treat_dim_0"),
                         rng.normal(size=(2, 3, 2))),
        },
        coords={"chain": [0, 1], "draw": [0, 1, 2]},
    )
    ss = xarray.Dataset(
        {"diverging": (("chain", "draw"), np.zeros((2, 3), dtype=bool)),
         "step_size": (("chain", "draw"), rng.uniform(size=(2, 3)))},
        coords={"chain": [0, 1], "draw": [0, 1, 2]},
    )
    od = xarray.Dataset(
        {"Heading_obs": (("obs",), rng.normal(size=4))},
        coords={"obs": [0, 1, 2, 3]},
    )
    cd = xarray.Dataset(
        {"tag": (("n",), np.array(["a", "b", "c"], dtype=object))},
        coords={"n": [0, 1, 2]},
    )
    return xarray.DataTree(children={
        "posterior": xarray.DataTree(name="posterior", dataset=post),
        "sample_stats": xarray.DataTree(name="sample_stats", dataset=ss),
        "constant_data": xarray.DataTree(name="constant_data", dataset=cd),
        "observed_data": xarray.DataTree(name="observed_data", dataset=od),
    })


def _cache_env(tmp_path, monkeypatch, *, enabled=True):
    monkeypatch.setenv(fc.ENV_DIR, str(tmp_path))
    if enabled:
        monkeypatch.setenv(fc.ENV_ENABLE, "1")
    else:
        monkeypatch.delenv(fc.ENV_ENABLE, raising=False)


def test_save_load_netcdf_roundtrip(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    meta = {"model": "tiny", "seed": 123}
    fc.save_snapshot("tiny", _tiny_idata(), meta=meta)
    assert (tmp_path / "tiny.nc").exists()
    out = fc.load_snapshot("tiny", expect=meta)
    src = _tiny_idata()
    for group in ("posterior", "sample_stats", "constant_data", "observed_data"):
        a, b = out[group], src[group]
        assert sorted(map(str, a.data_vars)) == sorted(map(str, b.data_vars))
        for v in a.data_vars:
            np.testing.assert_array_equal(a[v].values, b[v].values)
    # the string variable kept its values
    np.testing.assert_array_equal(
        out.constant_data["tag"].values.astype(str),
        src.constant_data["tag"].values.astype(str))


def test_load_snapshot_from_a_directory_with_the_cache_off(tmp_path, monkeypatch):
    _cache_env(tmp_path / "cache", monkeypatch)
    meta = {"model": "tiny", "seed": 123}
    fc.save_snapshot("tiny", _tiny_idata(), meta=meta)
    pinned = tmp_path / "pinned"
    pinned.mkdir()
    for suffix in (".nc", ".meta.json"):
        (tmp_path / "cache" / f"tiny{suffix}").rename(pinned / f"tiny{suffix}")
    monkeypatch.delenv(fc.ENV_ENABLE, raising=False)
    out = fc.load_snapshot("tiny", expect=meta, directory=pinned)
    assert "posterior" in out.children
    with pytest.raises(FileNotFoundError, match="pinned"):
        fc.load_snapshot("absent", directory=pinned)


def test_sha_mismatch_is_loud(tmp_path, monkeypatch):
    import json

    _cache_env(tmp_path, monkeypatch)
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 123})
    meta_path = tmp_path / "tiny.meta.json"
    info = json.loads(meta_path.read_text())
    info["sha256"] = "0" * len(info["sha256"])
    meta_path.write_text(json.dumps(info))
    with pytest.raises(fc.CacheMismatch, match="sha256"):
        fc.load_snapshot("tiny")


def test_layout_mismatch_is_loud(tmp_path, monkeypatch):
    import json

    _cache_env(tmp_path, monkeypatch)
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 123})
    meta_path = tmp_path / "tiny.meta.json"
    info = json.loads(meta_path.read_text())
    info["posterior_vars"] = ["not-a-var"]
    meta_path.write_text(json.dumps(info))
    with pytest.raises(fc.CacheMismatch, match="posterior layout"):
        fc.load_snapshot("tiny")


def test_meta_expect_mismatch_is_loud(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 123})
    with pytest.raises(fc.CacheMismatch, match="fit metadata mismatch"):
        fc.load_snapshot("tiny", expect={"seed": 456})


def test_load_or_fit_hit_and_miss(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    calls = {"n": 0}

    def fit_fn():
        calls["n"] += 1
        return _tiny_idata()

    out = fc.load_or_fit("tiny", fit_fn, meta={"seed": 123}, label="tiny fit")
    assert calls["n"] == 1
    assert "FIT-CACHE miss" in capsys.readouterr().out
    assert out is not None  # the full fit_fn return value
    out2 = fc.load_or_fit("tiny", fit_fn, meta={"seed": 123}, label="tiny fit")
    assert calls["n"] == 1  # cached, no refit
    logged = capsys.readouterr().out
    assert "FIT-CACHE hit" in logged and "tiny.nc" in logged
    np.testing.assert_array_equal(
        out2.posterior["mu0"].values, out.posterior["mu0"].values)


def test_disabled_is_a_noop(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch, enabled=False)
    out = fc.load_or_fit("tiny", _tiny_idata, meta={"seed": 123})
    assert capsys.readouterr().out == ""
    assert not (tmp_path / "tiny.nc").exists()
    assert out is not None


def test_slim_snapshot_roundtrips(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    slim = fc.slim_snapshot(_tiny_idata(), drop_groups=("sample_stats",),
                            drop_posterior=("mu",))
    assert "sample_stats" not in slim.children
    assert "mu" not in slim.posterior.data_vars
    fc.save_snapshot("slim", slim, meta={"seed": 123, "stripped": ["mu"]})
    out = fc.load_snapshot("slim", expect={"seed": 123, "stripped": ["mu"]})
    assert "sample_stats" not in out.children
    assert "mu" not in out.posterior.data_vars
    np.testing.assert_array_equal(
        out.posterior["mu_treat"].values,
        _tiny_idata().posterior["mu_treat"].values)


# --- input-data hashing ------------------------------------------------------

def _frame():
    import pandas as pd

    return pd.DataFrame({
        "heading": [0.1, -2.0, 3.0, 1.5],
        "treat": pd.Categorical(["a", "b", "a", "b"]),
        "animal": ["x", "y", "y", None],
        "n": np.array([1, 2, 3, 4], dtype=np.int64),
    })


def test_data_fingerprint_is_stable_and_sensitive():
    import pandas as pd

    df = _frame()
    h = fc.data_fingerprint(df)
    assert h == fc.data_fingerprint(_frame())
    # the index is not model input
    assert h == fc.data_fingerprint(df.set_axis([10, 11, 12, 13]))
    changed = df.copy()
    changed.loc[2, "heading"] = 3.0000001
    assert fc.data_fingerprint(changed) != h
    assert fc.data_fingerprint(df.iloc[:3]) != h            # dropped row
    assert fc.data_fingerprint(df.iloc[[1, 0, 2, 3]]) != h  # row order
    assert fc.data_fingerprint(df.rename(columns={"n": "m"})) != h
    assert fc.data_fingerprint(df.assign(n=df["n"].astype(float))) != h
    recoded = df.assign(treat=pd.Categorical(["a", "b", "a", "b"],
                                             categories=["b", "a"]))
    assert fc.data_fingerprint(recoded) != h
    # arrays and containers of arrays (PyMC-style inputs)
    arrs = {"y": df["heading"].to_numpy(), "g": np.array([0, 1, 1, 0])}
    assert fc.data_fingerprint(arrs) == fc.data_fingerprint(dict(arrs))
    assert (fc.data_fingerprint(arrs)
            != fc.data_fingerprint({**arrs, "g": np.array([0, 1, 1, 1])}))



def test_data_summary_absorbs_last_bit_drift_only():
    import pandas as pd

    df = _frame()
    ref = fc.data_summary(df)
    assert fc.compare_data_summary(fc.data_summary(_frame()), ref) == []
    # one ulp on every heading, as another CPU's arctan2 might give
    drift = df.assign(heading=np.nextafter(df["heading"].to_numpy(), np.inf))
    assert fc.data_fingerprint(drift) != fc.data_fingerprint(df)
    assert fc.compare_data_summary(fc.data_summary(drift), ref) == []

    def differs(other):
        return fc.compare_data_summary(fc.data_summary(other), ref) != []

    changed = df.copy()
    changed.loc[2, "heading"] = 3.0001
    assert differs(changed)
    assert differs(df.iloc[[1, 0, 2, 3]])                 # row order
    assert differs(df.iloc[:3])                           # dropped row
    assert differs(df.rename(columns={"n": "m"}))
    assert differs(df.assign(animal=["x", "y", "x", None]))
    assert differs(df.assign(treat=pd.Categorical(["a", "b", "a", "b"],
                                                  categories=["b", "a"])))
    assert differs(df.assign(heading=[0.1, -2.0, 3.0, np.nan]))


def test_load_or_fit_refits_when_data_changes(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    calls = {"n": 0}

    def fit_fn():
        calls["n"] += 1
        return _tiny_idata()

    df = _frame()
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=df)
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=_frame())
    assert calls["n"] == 1
    assert "FIT-CACHE hit" in capsys.readouterr().out

    stale = df.iloc[:3]  # e.g. an older unwrap-data checkout
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=stale)
    assert calls["n"] == 2
    assert "input data changed" in capsys.readouterr().out
    # the refit stored the new data's hash
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=stale)
    assert calls["n"] == 2


def test_load_or_fit_without_data_warns(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    fc.load_or_fit("tiny", _tiny_idata, meta={"seed": 1})
    assert "no input-data hash" in capsys.readouterr().out


def _legacy_snapshot():
    """A snapshot saved the old way, with no data hash."""
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 1})


def test_legacy_snapshot_is_refit_with_a_clear_message(
        tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    _legacy_snapshot()
    with pytest.raises(fc.MissingDataHash, match="predates input-data hashing"):
        fc.load_snapshot("tiny", data_sha256=fc.data_fingerprint(_frame()))
    # callers that don't ask for a data check are unaffected
    assert fc.load_snapshot("tiny", expect={"seed": 1}) is not None

    calls = {"n": 0}

    def fit_fn():
        calls["n"] += 1
        return _tiny_idata()

    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=_frame())
    assert calls["n"] == 1
    out = capsys.readouterr().out
    assert "predates input-data hashing" in out and "stamp_data_hash" in out


def test_adopt_env_stamps_legacy_snapshot(tmp_path, monkeypatch, capsys):
    import json

    _cache_env(tmp_path, monkeypatch)
    monkeypatch.setenv(fc.ENV_ADOPT, "1")
    _legacy_snapshot()
    calls = {"n": 0}

    def fit_fn():
        calls["n"] += 1
        return _tiny_idata()

    df = _frame()
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=df)
    assert calls["n"] == 0
    out = capsys.readouterr().out
    assert "FIT-CACHE adopt" in out and "FIT-CACHE hit" in out
    info = json.loads((tmp_path / "tiny.meta.json").read_text())
    assert info["data_sha256"] == fc.data_fingerprint(df)
    # once stamped, a different data set is a mismatch even with adopt on
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=df.iloc[:2])
    assert calls["n"] == 1


def test_adopt_env_never_overrides_other_checks(tmp_path, monkeypatch):
    import json

    _cache_env(tmp_path, monkeypatch)
    _legacy_snapshot()
    with pytest.raises(fc.CacheMismatch, match="fit metadata mismatch"):
        fc.load_snapshot("tiny", expect={"seed": 2},
                         data_sha256=fc.data_fingerprint(_frame()), adopt=True)
    info = json.loads((tmp_path / "tiny.meta.json").read_text())
    assert "data_sha256" not in info


def test_stamp_data_hash_backfills_once(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    _legacy_snapshot()
    df = _frame()
    digest = fc.stamp_data_hash("tiny", df)
    assert fc.load_snapshot("tiny", data_sha256=digest) is not None
    assert fc.stamp_data_hash("tiny", df) == digest  # idempotent
    with pytest.raises(fc.CacheMismatch, match="not overwriting"):
        fc.stamp_data_hash("tiny", df.iloc[:2])
    with pytest.raises(FileNotFoundError):
        fc.stamp_data_hash("absent", df)


def _drifted(df, ulps=4):
    """``df`` with its float column moved by a few ulps (another machine)."""
    out = df.copy()
    x = out["heading"].to_numpy(dtype=np.float64)
    for _ in range(ulps):
        x = np.nextafter(x, np.inf)
    out["heading"] = x
    return out


def _bats():
    """Two synthetic bats whose headings, swapped between them, keep every
    column moment of :func:`unwrap.fit_cache.data_summary` (the same sums,
    sum of squares, min, max and position-weighted sum)."""
    import pandas as pd

    return pd.DataFrame({
        "tag": ["A", "A", "B", "B"],
        "treatment": ["shift", "shift", "control", "control"],
        "HeadingRadians": [0.1, 0.5, 0.2, 0.4],
    })


def _swap_bats(df):
    out = df.copy()
    out["HeadingRadians"] = [0.2, 0.4, 0.1, 0.5]
    return out


def test_swapped_outcomes_between_bats_are_a_mismatch(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    calls = {"n": 0}

    def fit_fn():
        calls["n"] += 1
        return _tiny_idata()

    df = _bats()
    swapped = _swap_bats(df)
    # the summary alone can't tell them apart: that is what the cache used to trust
    assert fc.compare_data_summary(fc.data_summary(swapped), fc.data_summary(df)) == []
    fc.load_or_fit("bats", fit_fn, meta={"seed": 1}, data=df)
    capsys.readouterr()
    fc.load_or_fit("bats", fit_fn, meta={"seed": 1}, data=swapped)
    out = capsys.readouterr().out
    assert calls["n"] == 2
    assert "FIT-CACHE note" not in out
    assert "HeadingRadians: 4 of 4 rows differ" in out


def test_load_or_fit_reuses_on_float_drift_with_a_note(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    calls = {"n": 0}

    def fit_fn():
        calls["n"] += 1
        return _tiny_idata()

    df = _frame()
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=df)
    assert (tmp_path / "tiny.rows.json.gz").exists()
    capsys.readouterr()
    drifted = _drifted(df)
    assert fc.data_fingerprint(drifted) != fc.data_fingerprint(df)
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=drifted)
    out = capsys.readouterr().out
    assert calls["n"] == 1
    assert "FIT-CACHE note" in out and "FIT-CACHE hit" in out

    # a real change in one float value is still a mismatch
    changed = df.copy()
    changed.loc[0, "heading"] += 1e-6
    fc.load_or_fit("tiny", fit_fn, meta={"seed": 1}, data=changed)
    assert calls["n"] == 2
    assert "heading: 1 of 4 rows differ, first row 0" in capsys.readouterr().out


def test_drift_plus_a_changed_label_is_a_mismatch(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    df = _frame()
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 1},
                     data_sha256=fc.data_fingerprint(df), data=df)
    for other in (_drifted(df).assign(animal=["y", "x", "y", None]),   # relabelled rows
                  _drifted(df).iloc[[1, 0, 2, 3]],                     # reordered rows
                  _drifted(df).iloc[:3]):                              # dropped row
        with pytest.raises(fc.CacheMismatch, match="input data changed"):
            fc.load_snapshot("tiny", expect={"seed": 1},
                             data_sha256=fc.data_fingerprint(other), data=other)


def test_data_rows_round_trip_to_the_same_fingerprint(tmp_path):
    df = _frame().assign(heading=[0.1, np.nan, 3.0, 1.5])
    assert fc.save_data_rows(tmp_path / "rows.json.gz", df)
    back = fc.load_data_rows(tmp_path / "rows.json.gz")
    assert fc.data_fingerprint(back) == fc.data_fingerprint(df)
    assert fc.compare_data_rows(back, df) == []
    import pandas as pd
    assert not fc.save_data_rows(tmp_path / "t.json.gz",
                                 df.assign(t=pd.Timestamp("2020-01-01")))


def test_snapshot_without_rows_still_needs_the_exact_hash(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    df = _frame()
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 1},
                     data_sha256=fc.data_fingerprint(df))
    with pytest.raises(fc.CacheMismatch, match="no input rows are stored"):
        fc.load_snapshot("tiny", expect={"seed": 1},
                         data_sha256=fc.data_fingerprint(_drifted(df)), data=_drifted(df))


def test_rows_that_do_not_reproduce_the_stored_hash_are_ignored(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    df = _frame()
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 1},
                     data_sha256=fc.data_fingerprint(df), data=df)
    # someone overwrites the stored rows with the new table
    other = df.assign(heading=[9.0, 9.0, 9.0, 9.0])
    fc.save_data_rows(tmp_path / "tiny.rows.json.gz", other)
    with pytest.raises(fc.CacheMismatch, match="don't match its stored data hash"):
        fc.load_snapshot("tiny", expect={"seed": 1},
                         data_sha256=fc.data_fingerprint(other), data=other)


def test_stamp_data_rows_needs_the_stored_hash(tmp_path, monkeypatch, capsys):
    _cache_env(tmp_path, monkeypatch)
    df = _frame()
    fc.save_snapshot("tiny", _tiny_idata(), meta={"seed": 1},
                     data_sha256=fc.data_fingerprint(df))
    meta_before = (tmp_path / "tiny.meta.json").read_bytes()
    with pytest.raises(fc.CacheMismatch, match="not storing its rows"):
        fc.stamp_data_rows("tiny", _drifted(df))
    assert not (tmp_path / "tiny.rows.json.gz").exists()
    fc.stamp_data_rows("tiny", df)
    assert (tmp_path / "tiny.meta.json").read_bytes() == meta_before
    fc.load_snapshot("tiny", expect={"seed": 1},
                     data_sha256=fc.data_fingerprint(_drifted(df)), data=_drifted(df))
    assert "FIT-CACHE note" in capsys.readouterr().out


def test_names_with_a_dot_do_not_share_a_file(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    first, second = _tiny_idata(), _tiny_idata()
    second.posterior["mu0"][:] = 7.0
    fc.save_snapshot("prior_0.1", first)
    fc.save_snapshot("prior_0.5", second)
    assert (fc.load_snapshot("prior_0.5").posterior["mu0"] == 7.0).all()
    assert not (fc.load_snapshot("prior_0.1").posterior["mu0"] == 7.0).any()


def test_meta_can_hold_numpy_values_and_tuples(tmp_path, monkeypatch):
    _cache_env(tmp_path, monkeypatch)
    meta = {"seed": np.int64(3), "sd": np.float64(0.5), "window": (1, 2), "x": np.arange(3)}
    fits = []

    def fit():
        fits.append(1)
        return _tiny_idata()

    for _ in range(2):
        fc.load_or_fit("tiny", fit, meta=meta, data=_frame())
    assert len(fits) == 1
    with pytest.raises(TypeError, match="meta values"):
        fc.load_or_fit("other", fit, meta={"link": np.exp}, data=_frame())
    assert len(fits) == 1                          # refused before the fit runs
