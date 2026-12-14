"""Data for the black bear section of the periodic_not_circular notebook.

The camera-trap data come from Iannarilli, Gerber, Erb and Fieberg (2025),
"A 'how-to' guide for estimating animal diel activity using hierarchical
models", Journal of Animal Ecology 94(2), 182-194,
https://doi.org/10.1111/1365-2656.14213. The authors publish the data and
code at https://github.com/FabiolaIannarilli/HMs_Activity under the
Creative Commons Attribution 4.0 International licence. Nothing is copied
into this repository: the table is read from the authors' repository,
pinned to one commit, and checked against its MD5 digest.

The table is the authors' own preparation (their Tutorial 5): American
black bear (*Ursus americanus*) records from 100 camera sites in northern
Minnesota, 2016-2018, cut into one-hour occasions. Each row is one site,
one hour of the day and one season, with the number of occasions in which
a bear was recorded (``success``) and the number without one
(``failure``).
"""
import hashlib
import io
import urllib.request

import numpy as np
import pandas as pd

#: Commit of FabiolaIannarilli/HMs_Activity the table is read from.
SOURCE_COMMIT = "1757b82812a108eaf52616db95dc6ac32fe81069"
SOURCE_URL = (
    "https://raw.githubusercontent.com/FabiolaIannarilli/HMs_Activity/"
    f"{SOURCE_COMMIT}/data_output/occasions_cbind_Ursus_americanus_seasons.csv"
)
#: MD5 of the file at SOURCE_COMMIT (base R's tools::md5sum gives the same).
SOURCE_MD5 = "640b6059f886cf394e68ecd5e90dc606"

SEASON_LABELS = {"S": "Spring", "F": "Fall"}


def harmonics(time):
    """Daily harmonics of clock time in hours: 24 h and 12 h sine/cosine."""
    time = np.asarray(time, dtype=float)
    return {
        "cos24": np.cos(2 * np.pi * time / 24),
        "sin24": np.sin(2 * np.pi * time / 24),
        "cos12": np.cos(2 * np.pi * time / 12),
        "sin12": np.sin(2 * np.pi * time / 12),
    }


def load_black_bear_occasions(url=SOURCE_URL, md5=SOURCE_MD5):
    """Download the black bear occasion table and add model columns.

    Returns a DataFrame with one row per site, hour (0-23) and season:
    ``Site``, ``Time``, ``Season`` (categorical, Spring then Fall),
    ``success``, ``failure``, ``trials`` (= success + failure) and the
    harmonic predictors from :func:`harmonics`.
    """
    with urllib.request.urlopen(url, timeout=60) as response:
        raw = response.read()
    digest = hashlib.md5(raw).hexdigest()
    if md5 is not None and digest != md5:
        raise ValueError(f"black bear table changed: MD5 {digest}, expected {md5}")
    df = pd.read_csv(io.BytesIO(raw), index_col=0)
    df["Site"] = df["Site"].astype(str)
    df["Season"] = pd.Categorical(df["Season"].map(SEASON_LABELS),
                                  categories=["Spring", "Fall"])
    if df["Season"].isna().any():
        raise ValueError("unexpected Season code in the black bear table")
    df["trials"] = df["success"] + df["failure"]
    for name, values in harmonics(df["Time"]).items():
        df[name] = values
    return df.reset_index(drop=True)
