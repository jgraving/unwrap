"""The table of steps that the models are fitted to, and its scaled predictors."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi

DENS_MIN = 1.0
DENS_MAX = 64.0


def normalize(x):
    return (np.asarray(x, float) * 2.0) - 1.0


def log2_scale(x, min_size=DENS_MIN, max_size=DENS_MAX):
    x = np.asarray(x, float)
    return np.log2(x / min_size) / np.log2(max_size / min_size)


def design_matrix(order_vals, density_vals):
    """The scaled predictors of the prediction grids."""
    X = pd.DataFrame({"order": order_vals, "density": density_vals})
    X["t_order"] = normalize(X["order"].astype(float))
    X["t_density"] = normalize(log2_scale(X["density"].astype(float)))
    return X


def factor_levels(df):
    """Descending level vectors and the prediction grids (descending so
    legends/rows run largest -> smallest, as in the original figures)."""
    dens_levels = np.sort(df["density"].unique())[::-1]
    order_levels = np.sort(df["order"].unique())[::-1]
    return dens_levels, order_levels


def fit_table(merged_df):
    """The step-level modelling table: categorical ``animal_id``, wrapped
    ``y`` and the scaled predictors (the dead per-animal subsample branch
    of the original cell is dropped: ``n_samples_per_id`` was None)."""
    df = merged_df.copy()

    # Ensure categorical id
    df["animal_id"] = df["animal_id"].astype("category")

    # Wrap y to (-pi, pi]
    df["y"] = wrap_pi(df["direction"])
    df["t_density"] = normalize(log2_scale(df["density"].astype(float), DENS_MIN, DENS_MAX))
    df["t_order"] = normalize(df["order"].astype(float))

    print(f"num_samples: {df.shape[0]}")
    return df


def mean_direction_table(df):
    """One row per animal: the direction ``y`` of its mean step vector (the
    steps have equal length) and its scaled predictors."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    out = g.agg(C=("C", "sum"), S=("S", "sum"), t_density=("t_density", "first"),
                t_order=("t_order", "first")).reset_index()
    out["y"] = np.arctan2(out["S"], out["C"])
    return out.drop(columns=["C", "S"])
