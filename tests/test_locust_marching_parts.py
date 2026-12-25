"""`load_locust_marching` stops when files of the dataset are missing."""
import pandas as pd
import pytest

from unwrap import datasets

pytest.importorskip("pyarrow")


def write_part(folder, number):
    pd.DataFrame({"X": [0.0], "fname": [str(number)]}).to_parquet(
        folder / f"XY_part_{number:05d}.parquet")


def test_missing_parts_are_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(datasets, "LOCUST_MARCHING_PARTS", 4)
    for number in (0, 1, 3):
        write_part(tmp_path, number)
    with pytest.raises(RuntimeError, match=r"1 of 4 .*XY_part_00002\.parquet"):
        datasets.load_locust_marching(tmp_path)
    write_part(tmp_path, 2)
    assert datasets.load_locust_marching(tmp_path)["fname"].tolist() == ["0", "1", "2", "3"]
