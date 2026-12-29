"""Data for the black bear activity example.

The camera-trap data come from Iannarilli, Gerber, Erb and Fieberg (2025),
"A 'how-to' guide for estimating animal diel activity using hierarchical
models", Journal of Animal Ecology 94(2), 182-194,
https://doi.org/10.1111/1365-2656.14213. The authors publish the data and
code at https://github.com/FabiolaIannarilli/HMs_Activity under the
Creative Commons Attribution 4.0 International licence. The table is a
byte-for-byte copy of their file at commit 1757b82, kept in
``jgraving/unwrap-data`` (``bear_activity/``) so the example does not depend
on the authors' repository staying as it is, and checked against its MD5
digest by :func:`unwrap.datasets.load_black_bear_activity`.

The table is the authors' own preparation (their Tutorial 5): American
black bear (*Ursus americanus*) records from 100 camera sites in northern
Minnesota, 2016-2018, cut into one-hour occasions. Each row is one site,
one hour of the day and one season, with the number of occasions in which
a bear was recorded (``success``) and the number without one
(``failure``).
"""
import numpy as np
import pandas as pd

from unwrap.datasets import BLACK_BEAR_MD5, load_black_bear_activity

#: Commit of FabiolaIannarilli/HMs_Activity the unwrap-data copy was taken from.
SOURCE_COMMIT = "1757b82812a108eaf52616db95dc6ac32fe81069"
#: MD5 of the table (base R's tools::md5sum gives the same).
SOURCE_MD5 = BLACK_BEAR_MD5

SEASON_LABELS = {"S": "Spring", "F": "Fall"}
#: The name of each season in the figures and tables. The models and the saved fits
#: use the names of the original data (``Fall``).
SEASON_NAMES = {"Spring": "Spring", "Fall": "Autumn"}


def harmonics(time):
    """Daily harmonics of clock time in hours: 24 h and 12 h sine/cosine."""
    time = np.asarray(time, dtype=float)
    return {
        "cos24": np.cos(2 * np.pi * time / 24),
        "sin24": np.sin(2 * np.pi * time / 24),
        "cos12": np.cos(2 * np.pi * time / 12),
        "sin12": np.sin(2 * np.pi * time / 12),
    }


def hour_predictors(time):
    """The predictors of all models on the page: the hour as a number between -1
    (midnight) and 1 (the next midnight), its square, and :func:`harmonics`."""
    hour = (np.asarray(time, dtype=float) - 12) / 12
    return {"hour": hour, "hour_squared": hour ** 2, **harmonics(time)}


def load_black_bear_occasions(data_root=None, md5=SOURCE_MD5):
    """Load the black bear occasion table and add model columns.

    Reads the table from ``unwrap-data`` (``bear_activity/``, fetched on first
    use) through :func:`unwrap.datasets.load_black_bear_activity`. Returns a
    DataFrame with one row per site, hour (0-23) and season:
    ``Site``, ``Time``, ``Season`` (categorical, Spring then Fall),
    ``success``, ``failure``, ``trials`` (= success + failure) and the
    predictors from :func:`hour_predictors`.
    """
    df = load_black_bear_activity(data_root, md5=md5)
    df["Site"] = df["Site"].astype(str)
    df["Season"] = pd.Categorical(df["Season"].map(SEASON_LABELS),
                                  categories=["Spring", "Fall"])
    if df["Season"].isna().any():
        raise ValueError("unexpected Season code in the black bear table")
    df["trials"] = df["success"] + df["failure"]
    for name, values in hour_predictors(df["Time"]).items():
        df[name] = values
    return df.reset_index(drop=True)
