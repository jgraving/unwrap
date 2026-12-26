"""The periwinkle data (notebooks/periwinkle_rotation/periwinkle_rotation.ipynb).

Headings and distances moved by 31 small blue periwinkles after they were
transplanted downshore (Fisher 1993, Appendix B.20). Distances are in
centimetres, headings in radians clockwise from north. The file is Bambi's
``periwinkles`` dataset, pinned in ``jgraving/unwrap-data``
(``periwinkles/periwinkles.csv``) at :data:`DATA_REVISION` and checked
against :data:`DATA_SHA256`, so the analysis no longer depends on an
unpinned download.

:func:`load_model_table` adds the model's predictor and the two
angular frames: the original headings, and the same headings rotated by
:data:`ROTATION` (pi/2), both wrapped to [-pi, pi) with
:func:`unwrap.link.numpy.circular_modulo`.
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

from unwrap import pinned
from unwrap.link.numpy import circular_modulo

#: unwrap-data commit holding ``periwinkles/periwinkles.csv``
DATA_REVISION = "6bbc7aa7541d4f85b90032ff8e48fb1857bbdb46"
DATA_FILE = "periwinkles/periwinkles.csv"
#: SHA-256 of the file; identical to Bambi's ``periwinkles.csv``
#: (figshare file 34446077)
DATA_SHA256 = "50da9791b7a66fbcc9ea4dd828dc7a3a66d5e067faf10f3bfd143af6c590923a"
#: where the file is downloaded when no checkout holds it
DATA_CACHE = Path.home() / ".cache" / "unwrap-pinned" / "periwinkles"
#: the arbitrary global rotation of the second frame
ROTATION = np.pi / 2
#: the two angular frames: response column of each
FRAMES = {"original": "direction_unshifted", "rotated": "direction_shifted"}


def data_path(data_root=None, *, download=True) -> Path:
    """The pinned CSV, checked against :data:`DATA_SHA256`.

    ``data_root`` (or ``UNWRAP_DATA_ROOT``) may name an unwrap-data checkout
    or a directory that holds one as ``unwrap-data/``; otherwise the file is
    downloaded once at :data:`DATA_REVISION` into :data:`DATA_CACHE`.
    """
    candidates = []
    for root in (data_root, os.environ.get("UNWRAP_DATA_ROOT")):
        if root:
            candidates += [Path(root), Path(root) / "unwrap-data"]
    for root in candidates:
        if (root / DATA_FILE).is_file():
            return pinned.fetch(root, {DATA_FILE: DATA_SHA256}, DATA_REVISION) / DATA_FILE
    root = pinned.fetch(DATA_CACHE / DATA_REVISION, {DATA_FILE: DATA_SHA256},
                        DATA_REVISION, download=download)
    return root / DATA_FILE


def load_model_table(data_root=None):
    """The modelling table.

    Returns
    -------
    pandas.DataFrame
        31 rows: ``distance`` (cm) and ``direction`` (radians) as published,
        ``log_distance`` = log1p(distance) (the model's predictor),
        ``direction_unshifted`` (the original frame) and
        ``direction_shifted`` (rotated by pi/2), both in [-pi, pi).
    """
    df = pd.read_csv(data_path(data_root))
    df["log_distance"] = np.log1p(df["distance"])
    df["direction_unshifted"] = circular_modulo(df["direction"])
    df["direction_shifted"] = circular_modulo(df["direction"] + ROTATION)
    return df
