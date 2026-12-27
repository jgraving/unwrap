"""Preprocessing for notebooks/bat_homing/bat_homing.ipynb.

Raw GPS tracks (lat/lon) from the echolocating-bat homing study are
resampled into steps of 20 m (:func:`homing_steps`), with per-tag metadata
(treatment and destination) attached and goal-relative bearings (distance along the
heading and angle error to the destination) computed: for the point
goal (roost) and the polygon goal (Agamon Hula Lake, via a
harmonic/Laplace field solved on a metric grid).

The notebook has one call per stage.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import Point

from unwrap.circular import circular_mean, resultant_length
from unwrap.datasets import bat_homing_lake_outline_path
from unwrap.targets import direction_field, direction_to_area, direction_to_point
from unwrap.trajectory import rediscretize_latlon

#: Straight-line length of a step (m).
STEP_LENGTH_M = 20.0
#: A track is split where two fixes are more than 10 steps or 2 minutes apart.
#: The recorded times are in days.
MAX_GAP_STEPS = 10
MAX_GAP_DAYS = 120 / 86400
#: Spacing of the points filled in between fixes (m).
TOLERANCE_M = 0.25


def homing_steps(tracks, step_length=STEP_LENGTH_M, n_jobs=-1):
    """The GPS tracks (:func:`unwrap.datasets.load_bat_homing_tracks`)
    resampled into steps of ``step_length`` metres. One row per point, in
    order of tag and time (:func:`unwrap.trajectory.rediscretize_latlon`)."""
    points = rediscretize_latlon(
        tracks, step_length, trajectory="tag", time="time",
        keep=["afterLocalization"], max_distance=MAX_GAP_STEPS * step_length,
        max_time=MAX_GAP_DAYS, tolerance=TOLERANCE_M, n_jobs=n_jobs)
    return points.sort_values(["tag", "time"]).reset_index(drop=True)


def merge_tag_metadata(
    rediscretized_ll_df: pd.DataFrame,
    meta_df: pd.DataFrame,
) -> pd.DataFrame:
    """Attach per-tag metadata (treatment, destination) to the
    rediscretized steps.

    One row per tag is built from ``meta_df`` (duplicates are collapsed:
    ``treatment``/``treatmentName`` first, the ``flyHome``/``flyAgamon``
    destination flags maxed, and ``destination`` derived from the flags:
    Roost / Agamon / Unknown), with warnings if any tag is inconsistent
    (both flags set, or more than one treatment per tag). The result is
    the left merge with the rediscretized table (``many_to_one``), plus
    a combined ``treat_dest`` label ("treatmentName — destination").
    """

    # ---- 1) Build a clean per-tag metadata table ----
    tag_col = "tag"

    need_cols = [tag_col, "treatment", "treatmentName", "flyHome", "flyAgamon"]
    missing = [c for c in need_cols if c not in meta_df.columns]
    if missing:
        raise ValueError(f"meta_df is missing columns: {missing}")

    m = meta_df[need_cols].copy()

    # Coerce destination flags to 0/1
    for c in ["flyHome", "flyAgamon"]:
        m[c] = pd.to_numeric(m[c], errors="coerce").fillna(0).astype(int)

    # Optional: sanity check if both are 1 for any tag
    both = m.groupby(tag_col)[["flyHome", "flyAgamon"]].max()
    bad = both[(both["flyHome"] == 1) & (both["flyAgamon"] == 1)]
    if len(bad):
        print("WARNING: these tags have flyHome==1 AND flyAgamon==1 (check meta_df):")
        print(bad.index.to_list())

    # Create destination label
    def destination_label(row):
        if row["flyHome"] == 1:
            return "Roost"
        if row["flyAgamon"] == 1:
            return "Agamon"
        return "Unknown"

    # Collapse to one row per tag (robust to duplicates)
    # - treatment / treatmentName should be consistent per tag; we take first but also check
    chk = m.groupby(tag_col).agg(
        n_treat=("treatment", lambda x: x.nunique(dropna=True)),
        n_name=("treatmentName", lambda x: x.nunique(dropna=True)),
    )
    if (chk["n_treat"] > 1).any() or (chk["n_name"] > 1).any():
        print("WARNING: Some tags have multiple treatments/treatmentNames in meta_df.")
        print(chk[(chk["n_treat"] > 1) | (chk["n_name"] > 1)].head(20))

    meta_by_tag = (
        m.groupby(tag_col, as_index=False)
         .agg(
             treatment=("treatment", "first"),
             treatmentName=("treatmentName", "first"),
             flyHome=("flyHome", "max"),
             flyAgamon=("flyAgamon", "max"),
         )
    )

    meta_by_tag["destination"] = meta_by_tag.apply(destination_label, axis=1)

    # If you want a combined label (handy for plotting facets/legends)
    meta_by_tag["treat_dest"] = (
        meta_by_tag["treatmentName"].astype(str) + " — " + meta_by_tag["destination"].astype(str)
    )

    print("meta_by_tag rows:", len(meta_by_tag), "unique tags:", meta_by_tag[tag_col].nunique())


    # ---- 2) Merge into your rediscretized lat/lon dataframe ----
    # (use validate so pandas enforces many rows per tag in tracks, one row per tag in meta)
    rediscretized_ll_w_meta_df = rediscretized_ll_df.merge(
        meta_by_tag,
        on=tag_col,
        how="left",
        validate="many_to_one",
    )

    # # If you also want it on raw_track_df:
    # raw_track_w_meta_df = raw_track_df.merge(
    #     meta_by_tag,
    #     on=tag_col,
    #     how="left",
    #     validate="many_to_one",
    # )

    print("resampled rows:", len(rediscretized_ll_w_meta_df))
    print("missing treatment rows:",
          rediscretized_ll_w_meta_df["treatment"].isna().sum(),
          " (tags missing:",
          rediscretized_ll_w_meta_df.loc[rediscretized_ll_w_meta_df["treatment"].isna(), tag_col].nunique(),
          ")"
    )
    return rediscretized_ll_w_meta_df

# ============================================================
# Harmonic-field target bearing for a POLYGON goal (LAKE) OR:
# Smoothed-distance (EDT + Gaussian blur) target bearing.
#
# Lake destination ("Agamon"):
#   - dist_to_lake_m: true Euclidean distance to shoreline (polygon boundary)
#   - bearing_to_lake: bearing of the chosen target direction (−∇u)
#   - dist_to_lake_grad_m: distance along the (−∇u) ray to first lake intersection
#
# Home destination:
#   - distance + bearing to roost point (single point target)
#
# Output columns added (without dropping anything else):
#   x_m, y_m
#   dist_to_roost_m, dist_to_lake_m, dist_to_lake_grad_m
#   dist_to_dest_m (Euclidean for lake), dist_to_dest_grad_m (optional alt for lake)
#   dx_step_m, dy_step_m, step_len_m, step_bearing_deg
#   bearing_to_dest_deg
#   flightAngDiffDest_deg, flightAngDiffDest_rad
# ============================================================


# -------------------------
# basic helpers
# -------------------------
def wrap_deg(angle_deg: np.ndarray) -> np.ndarray:
    """Wrap degrees to (-180, 180]."""
    return (np.asarray(angle_deg, float) + 180.0) % 360.0 - 180.0

def bearing_deg_from_xy(dx: np.ndarray, dy: np.ndarray) -> np.ndarray:
    """
    Bearing in degrees FROM North, clockwise (0=N, 90=E).
    Using dx,dy in a metric projected CRS (e.g., UTM).
    """
    dx = np.asarray(dx, float)
    dy = np.asarray(dy, float)
    ang = np.degrees(np.arctan2(dx, dy))  # atan2(x,y) => clockwise from north
    return (ang + 360.0) % 360.0

#: The target field of the lake and its name in :func:`unwrap.targets.direction_field`.
LAKE_FIELDS = {"harmonic": "harmonic", "smoothed_distance": "smoothed_distance",
               "average_direction": "average"}

def make_dest_label(flyHome: pd.Series, flyAgamon: pd.Series) -> pd.Series:
    """Choose destination label per row."""
    flyHome = pd.to_numeric(flyHome, errors="coerce").fillna(0).astype(int)
    flyAgamon = pd.to_numeric(flyAgamon, errors="coerce").fillna(0).astype(int)
    return pd.Series(
        np.select(
            [
                (flyHome == 1) & (flyAgamon == 0),
                (flyAgamon == 1) & (flyHome == 0),
                (flyAgamon == 1) & (flyHome == 1),
            ],
            ["Home", "Agamon", "Ambiguous"],
            default="Unknown",
        ),
        index=flyHome.index,
    )

def lake_direction_field(lake_poly_m, x, y, lake_field="harmonic", *, resolution=20.0,
                         margin=None, smooth_sigma_pix=3.0):
    """The direction to the lake (:func:`unwrap.targets.direction_field`) on the
    grid of the analysis: ``"harmonic"``, ``"smoothed_distance"`` or
    ``"average_direction"``."""
    if lake_field not in LAKE_FIELDS:
        raise ValueError(f"lake_field must be one of {sorted(LAKE_FIELDS)}, got {lake_field!r}")
    if margin is None:
        left, low, right, high = lake_poly_m.bounds
        margin = max(1000.0, 0.10 * max(
            max(right, np.nanmax(x)) - min(left, np.nanmin(x)),
            max(high, np.nanmax(y)) - min(low, np.nanmin(y))))
    # Rounded outward to whole kilometres, the grid of the smoothed distance
    # does not move with sub-metre differences in the outermost steps.
    return direction_field(
        lake_poly_m, x, y, method=LAKE_FIELDS[lake_field], resolution=resolution, margin=margin,
        smoothing=smooth_sigma_pix * resolution,
        round_to=1000.0 if lake_field == "smoothed_distance" else None)

# ============================================================
# MAIN function you call
# ============================================================
def add_dist_and_angle_to_destination(
    rediscretized_ll_w_meta_df: pd.DataFrame,
    *,
    LAKE_GEOJSON = None,
    METRIC_EPSG: int = 32636,
    ROOST_LAT: float = 33.112373,
    ROOST_LON: float = 35.584135,
    # numerical knobs (not model params)
    lake_grid_res_m: float = 20.0,
    lake_domain_margin_m: float | None = None,
    # NEW: choose target field for lake
    lake_field: str = "harmonic",          # {"harmonic","smoothed_distance","average_direction"}
    lake_smooth_sigma_pix: float = 3.0,    # only used when lake_field="smoothed_distance"
    tag_col: str = "tag",
    time_col: str = "time",
    lat_col: str = "lat",
    lon_col: str = "lon",
):
    """
    Adds distances + bearings + angle error.

    Lake ("Agamon"):
      - dist_to_lake_m: Euclidean distance to shoreline
      - dist_to_lake_grad_m: distance along chosen field ray to first lake intersection
      - bearing_to_dest_deg: chosen field bearing

    Home:
      - distance + bearing to roost point
    """
    df = rediscretized_ll_w_meta_df.copy()

    need = [tag_col, time_col, lat_col, lon_col, "flyHome", "flyAgamon"]
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df["flyHome"] = pd.to_numeric(df["flyHome"], errors="coerce").fillna(0).astype(int)
    df["flyAgamon"] = pd.to_numeric(df["flyAgamon"], errors="coerce").fillna(0).astype(int)
    df["dest"] = make_dest_label(df["flyHome"], df["flyAgamon"])

    # Resolve the default only when loading the polygon, not in worker imports.
    if LAKE_GEOJSON is None:
        LAKE_GEOJSON = bat_homing_lake_outline_path()
    lake_4326 = gpd.read_file(LAKE_GEOJSON).to_crs(4326)
    lake_poly_4326 = lake_4326.unary_union
    lake_poly_m = gpd.GeoSeries([lake_poly_4326], crs=4326).to_crs(METRIC_EPSG).iloc[0]

    # roost point in metric CRS
    roost_pt_m = gpd.GeoSeries([Point(ROOST_LON, ROOST_LAT)], crs=4326).to_crs(METRIC_EPSG).iloc[0]
    ROOST_X, ROOST_Y = roost_pt_m.x, roost_pt_m.y

    # project track points to metric CRS
    df = df.dropna(subset=[lat_col, lon_col]).copy()
    pts_m = gpd.GeoSeries(
        gpd.points_from_xy(df[lon_col].astype(float), df[lat_col].astype(float)),
        crs=4326
    ).to_crs(METRIC_EPSG)

    df["x_m"] = pts_m.x.to_numpy()
    df["y_m"] = pts_m.y.to_numpy()

    x, y = df["x_m"].to_numpy(), df["y_m"].to_numpy()
    roost = direction_to_point(x, y, (ROOST_X, ROOST_Y))
    lake = direction_to_area(x, y, lake_direction_field(
        lake_poly_m, x, y, lake_field, resolution=lake_grid_res_m,
        margin=lake_domain_margin_m, smooth_sigma_pix=lake_smooth_sigma_pix))
    df["dist_to_roost_m"] = roost["distance"].to_numpy()
    # to the shoreline, and along the lake direction to the shoreline
    df["dist_to_lake_m"] = lake["distance"].to_numpy()
    df["dist_to_lake_grad_m"] = lake["distance_along"].to_numpy()
    df["bearing_to_dest_deg"] = np.select(
        [df["dest"].eq("Home"), df["dest"].eq("Agamon")],
        [(np.degrees(target["bearing"]) + 360.0) % 360.0 for target in (roost, lake)], np.nan)

    # dist_to_dest: keep original Euclidean distance definition
    df["dist_to_dest_m"] = np.where(
        df["dest"].eq("Home"),
        df["dist_to_roost_m"],
        np.where(df["dest"].eq("Agamon"), df["dist_to_lake_m"], np.nan)
    )

    # alt distance consistent with chosen ray
    df["dist_to_dest_grad_m"] = np.where(
        df["dest"].eq("Home"),
        df["dist_to_roost_m"],
        np.where(df["dest"].eq("Agamon"), df["dist_to_lake_grad_m"], np.nan)
    )

    # step vectors and bearing (within tag)
    df = df.sort_values([tag_col, time_col]).reset_index(drop=True)
    df["dx_step_m"] = df.groupby(tag_col)["x_m"].diff().to_numpy()
    df["dy_step_m"] = df.groupby(tag_col)["y_m"].diff().to_numpy()
    df["step_len_m"] = np.hypot(df["dx_step_m"], df["dy_step_m"])

    df["step_bearing_deg"] = bearing_deg_from_xy(
        df["dx_step_m"].to_numpy(),
        df["dy_step_m"].to_numpy()
    )
    df.loc[~np.isfinite(df["step_len_m"]) | (df["step_len_m"] <= 0), "step_bearing_deg"] = np.nan

    # angle error (circular, centered at 0)
    df["flightAngDiffDest_deg"] = wrap_deg(df["step_bearing_deg"] - df["bearing_to_dest_deg"])
    df["flightAngDiffDest_rad"] = np.deg2rad(df["flightAngDiffDest_deg"])

    return df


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


def observed_table(df_track):
    """The observed bearings under each treatment, one row each: the number of
    bats and bearings, the mean resultant length of the bearings within an individual
    (lowest, median and highest bat) and of the bats' mean directions, and the
    mean of those directions in degrees from the goal."""
    rows = {}
    for treatment, steps in df_track.groupby("treatmentName", observed=True, sort=False):
        bats = [bat["HeadingRadians"].to_numpy() for _, bat in steps.groupby("tag", observed=True)]
        within = np.array([float(resultant_length(b)) for b in bats])
        means = np.array([float(circular_mean(b)) for b in bats])
        rows[treatment] = {
            "bats": len(bats), "bearings": len(steps),
            "within individuals: lowest": within.min(), "within individuals: median": np.median(within),
            "within individuals: highest": within.max(),
            "between individuals": float(resultant_length(means)),
            "mean direction (°)": np.rad2deg(float(circular_mean(means)))}
    order = df_track.drop_duplicates("treatment").sort_values("treatment")["treatmentName"]
    return pd.DataFrame.from_dict(rows, orient="index").loc[list(order)].rename_axis("treatment")
