"""The sandhopper headings of Rivest and Kato (2019), and their mean direction.

The data are downloaded from the R package CircularRegression 0.5.1 (GPL-3) and
are not stored in this repository. Its table has 72 individuals, and 59 have the wind
and eye measurements. The paper does not define the eye asymmetry in the text;
here it is the log ratio of the right and the left eye's area (diameter times
diameter), in standard deviations. Maximum likelihood with this definition gives
concentrations of 4.15 and 4.55, against 4.17 and 4.56 in their Table 2.
"""
import hashlib
from pathlib import Path
import tempfile
import urllib.request

import numpy as np
import pandas as pd

URL = "https://raw.githubusercontent.com/cran/CircularRegression/0.5.1/data/Sandhopper.rda"
SHA256 = "c25ccd526578a0666f09a57db08e36c27c0e93c1f5fd3a04974b46cbcd8bcee7"
#: Releases of each individual.
TRIALS = 5


def load():
    """Download the table and return the headings and predictors, one row per individual.

    Angles are in radians and the wind speed in hundreds of the table's unit."""
    import pyreadr
    raw = urllib.request.urlopen(URL, timeout=60).read()
    assert hashlib.sha256(raw).hexdigest() == SHA256
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "s.rda"
        path.write_bytes(raw)
        table = next(iter(pyreadr.read_r(str(path)).values()))
    eyes = ["Odmx", "Odmn", "Osmx", "Osmn"]
    table = table.dropna(subset=["DirW", "SpeedW", *eyes]).reset_index(drop=True)
    assert len(table) == 59
    eye = np.log(table.Odmx * table.Odmn / (table.Osmx * table.Osmn)).to_numpy()
    return dict(
        y=np.radians(table[[f"LN{i + 1}" for i in range(TRIALS)]].to_numpy(float)),
        sun=np.radians(table.Azimuth.to_numpy(float))[:, None],
        wind=np.radians(table.DirW.to_numpy(float))[:, None],
        speed=table.SpeedW.to_numpy(float)[:, None] / 100,
        eye=(eye / eye.std())[:, None],
        trial=np.arange(TRIALS, dtype=float)[None])


def mean_direction(b, d, lib):
    """Rivest and Kato's equation 11. ``b`` holds the six coefficients."""
    atan2 = getattr(lib, "arctan2")
    return atan2(
        lib.sin(d["sun"]) + b[0] * lib.sin(d["wind"]) + b[2] * d["speed"] * lib.sin(d["wind"])
        + b[4] * d["eye"] + b[5] * d["trial"],
        lib.cos(d["sun"]) + b[0] * lib.cos(d["wind"]) + b[1]
        + b[2] * d["speed"] * lib.cos(d["wind"]) + b[3] * d["eye"])
