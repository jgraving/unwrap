"""The bat homing modeling table (one row per re-discretized homing step).
Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd



# ---------------------------------------------------------------------------
# Modeling table
# ---------------------------------------------------------------------------

def build_modeling_table(track_w_treat: pd.DataFrame, *,
                         require_ray_distance: bool = False) -> pd.DataFrame:
    """Build the full-trajectory modeling table (the step-level rows used
    by every model).

    Keeps the usable rows (tag, destination angle error, treatment -- and
    the along-destination distance where present); converts the degree
    angle error ``flightAngDiffDest_deg`` to the wrapped radial
    observation ``HeadingRadians`` in (-pi, pi]; marks ``tag`` and
    ``treatment`` categorical; and standardizes ``log_dist`` into
    ``z_log_dist`` when the distance column is present.
    """
    angle_col = "flightAngDiffDest_deg"   # degrees
    after_col = "afterLocalization"       # 0/1 (or bool)  (kept, NOT used to filter)
    tag_col   = "tag"
    dist_col  = "dist_to_dest_grad_m"     # meters (already computed in df)

    # -------------------------
    # 1) Preprocess (FULL trajectory)
    # -------------------------
    df_track = track_w_treat.copy()

    # Keep only usable rows: a step needs its tag, treatment and goal-relative
    # angle. The along-field distance is not required: it is NaN where the
    # field's ray misses the lake polygon, although the target bearing there
    # is defined, and no model uses it.
    # ``require_ray_distance=True`` keeps the earlier filter, which also
    # dropped those rows (13,406 at 20 m), for analyses whose pinned fits
    # were made on that table.
    need = [tag_col, angle_col, "treatment"]
    if require_ray_distance and dist_col in df_track.columns:
        need.append(dist_col)

    df_track = df_track.dropna(subset=need).copy()

    # Degrees -> radians; wrap to (-pi, pi]
    theta = np.deg2rad(np.mod(pd.to_numeric(df_track[angle_col], errors="coerce"), 360.0))
    df_track["HeadingRadians"] = (theta + np.pi) % (2 * np.pi) - np.pi
    df_track = df_track.dropna(subset=["HeadingRadians"]).copy()

    # Categorical columns
    df_track[tag_col] = df_track[tag_col].astype("category")
    df_track["treatment"] = df_track["treatment"].astype("category")

    # Keep afterLocalization around as int if present (not filtering here)
    if after_col in df_track.columns:
        df_track[after_col] = pd.to_numeric(df_track[after_col], errors="coerce").fillna(0).astype(int)

    # Optional: standardize log distance if available
    if dist_col in df_track.columns:
        df_track["log_dist"] = np.log1p(pd.to_numeric(df_track[dist_col], errors="coerce"))
        log_mean = float(df_track["log_dist"].mean())
        log_sd   = float(df_track["log_dist"].std(ddof=0))
        df_track["z_log_dist"] = (df_track["log_dist"] - log_mean) / (log_sd if log_sd > 0 else 1.0)

        print("log_dist mean:", log_mean, "sd:", log_sd)
    else:
        print(f"Note: {dist_col} not found, skipping log_dist / z_log_dist.")

    print("Full-trajectory rows:", len(df_track))
    print("Full-trajectory tags:", df_track[tag_col].nunique())
    print("Treatments:", df_track["treatment"].cat.categories.tolist())

    return df_track
