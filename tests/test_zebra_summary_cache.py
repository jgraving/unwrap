"""The disk cache of the zebra figure's summaries (``zebra_group_escape.summary_cache``)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

from zebra_group_escape import summary_cache as zc  # noqa: E402

INPUTS = {"fits": {"fit.nc": "abc"}, "steps": "def"}


def _counter():
    calls = []

    def summary(fit, scale=1.0):
        calls.append(scale)
        return {"value": np.arange(3) * scale, "table": pd.DataFrame({"a": [scale]})}

    return calls, summary


def test_second_call_reads_the_stored_result(tmp_path):
    calls, f = _counter()
    first = zc.SummaryCache(tmp_path, INPUTS)(f, None, scale=0.1)
    cache = zc.SummaryCache(tmp_path, INPUTS)
    again = cache(f, None, scale=0.1)
    assert calls == [0.1] and len(cache.hits) == 1 and not cache.misses
    np.testing.assert_array_equal(again["value"], first["value"])
    pd.testing.assert_frame_equal(again["table"], first["table"])


def test_any_changed_input_computes_again(tmp_path, monkeypatch):
    calls, f = _counter()
    zc.SummaryCache(tmp_path, INPUTS)(f, None)
    zc.SummaryCache(tmp_path, INPUTS)(f, None, scale=2.0)                  # argument
    zc.SummaryCache(tmp_path, {**INPUTS, "steps": "x"})(f, None)           # data
    zc.SummaryCache(tmp_path, {**INPUTS, "fits": {"fit.nc": "y"}})(f, None)  # fit
    with monkeypatch.context() as m:
        m.setattr(zc, "code_hash", lambda: "edited")
        zc.SummaryCache(tmp_path, INPUTS)(f, None)                         # code
    with monkeypatch.context() as m:
        m.setattr(zc, "library_version", lambda name: "0")
        zc.SummaryCache(tmp_path, INPUTS)(f, None)                         # libraries
    assert len(calls) == 6
    zc.SummaryCache(tmp_path, INPUTS)(f, None)
    assert len(calls) == 6


def test_code_hash_follows_the_source(tmp_path):
    (tmp_path / "a.py").write_text("x = 1\n")
    before = zc.code_hash(["a.py"], tmp_path)
    (tmp_path / "a.py").write_text("x = 2\n")
    assert zc.code_hash(["a.py"], tmp_path) != before
    assert zc.code_hash()           # every listed module exists


def test_table_hash_follows_values_and_columns():
    df = pd.DataFrame({"a": [1.0, 2.0], "t": pd.Categorical(["x", "y"])})
    assert zc.table_hash(df) == zc.table_hash(df.copy())
    assert zc.table_hash(df) != zc.table_hash(df.assign(a=[1.0, 2.1]))
    assert zc.table_hash(df) != zc.table_hash(df.rename(columns={"a": "b"}))


def test_damaged_file_is_replaced_and_cache_can_be_off(tmp_path):
    calls, f = _counter()
    zc.SummaryCache(tmp_path, INPUTS)(f, None)
    (path,) = tmp_path.glob("*.pkl")
    path.write_bytes(path.read_bytes()[:5])
    zc.SummaryCache(tmp_path, INPUTS)(f, None)
    assert len(calls) == 2
    zc.SummaryCache(None, INPUTS)(f, None)
    assert len(calls) == 3 and len(list(tmp_path.iterdir())) == 1
