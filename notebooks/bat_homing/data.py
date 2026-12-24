"""Preprocessing for notebooks/bat_homing/bat_homing.ipynb.

Raw GPS tracks (lat/lon) from the echolocating-bat homing study are
resampled into steps of 20 m (:func:`bat_steps`), with per-tag metadata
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
from shapely.geometry import Point, LineString
from shapely.prepared import prep

from unwrap.datasets import bat_homing_lake_outline_path
from unwrap.trajectory import rediscretize_latlon

#: Straight-line length of a step (m).
STEP_LENGTH_M = 20.0
#: A track is split where two fixes are more than 10 steps or 2 minutes apart.
#: The recorded times are in days.
MAX_GAP_STEPS = 10
MAX_GAP_DAYS = 120 / 86400
#: Spacing of the points filled in between fixes (m).
TOLERANCE_M = 0.25


def bat_steps(tracks, step_length=STEP_LENGTH_M, n_jobs=-1):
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
    def _dest_label(row):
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

    meta_by_tag["destination"] = meta_by_tag.apply(_dest_label, axis=1)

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

# -------------------------
# polygon mask on grid (lake interior)
# -------------------------
def polygon_mask_on_grid(lake_poly_m, x_centers, y_centers, chunk=200_000):
    """
    Return boolean mask (ny,nx) where True means the grid point is inside the lake polygon.
    Uses shapely vectorized if available; otherwise chunked contains.
    """
    X, Y = np.meshgrid(x_centers, y_centers)  # (ny,nx)
    xx = X.ravel()
    yy = Y.ravel()

    # Fast path: shapely 2.x vectorized predicates (if present)
    try:
        import shapely
        pts = shapely.points(xx, yy)
        inside = shapely.contains(lake_poly_m, pts)
        return np.asarray(inside, dtype=bool).reshape(Y.shape)
    except Exception:
        pass

    # Older shapely: chunked loop with prepared geometry
    lake_prep = prep(lake_poly_m)
    inside = np.zeros(xx.size, dtype=bool)
    for a in range(0, xx.size, int(chunk)):
        b = min(xx.size, a + int(chunk))
        inside[a:b] = [lake_prep.contains(Point(x, y)) for x, y in zip(xx[a:b], yy[a:b])]
    return inside.reshape(Y.shape)

# -------------------------
# Solve Laplace outside lake, Dirichlet BC: lake=0, outer boundary=1
# -------------------------
def solve_laplace_dirichlet(mask_lake, *, max_iter=20_000, tol=1e-5):
    """
    Solve ∇²u=0 on grid cells where mask_lake=False and not on boundary.
    Dirichlet:
      - u=0 inside lake (mask_lake=True)
      - u=1 on outer boundary (edges)
    Returns u (ny,nx).

    Implementation:
      - Try SciPy sparse CG for speed/robustness
      - Fall back to Jacobi iteration (no extra deps)
    """
    ny, nx = mask_lake.shape

    # Fixed values
    u = np.ones((ny, nx), dtype=float)
    u[mask_lake] = 0.0

    # Outer boundary fixed to 1
    u[0, :] = 1.0
    u[-1, :] = 1.0
    u[:, 0] = 1.0
    u[:, -1] = 1.0

    # Unknowns are "free" cells excluding lake and excluding boundary edges
    free = (~mask_lake).copy()
    free[0, :] = free[-1, :] = free[:, 0] = free[:, -1] = False
    free_flat = np.flatnonzero(free.ravel())

    # ---------- fast path: SciPy sparse ----------
    try:
        import scipy.sparse as sp
        import scipy.sparse.linalg as spla

        idx = -np.ones((ny, nx), dtype=int)
        idx.ravel()[free_flat] = np.arange(free_flat.size)
        n = free_flat.size
        if n == 0:
            return u

        A = sp.lil_matrix((n, n), dtype=float)
        b = np.zeros(n, dtype=float)

        def add_neighbor(eq_i, r, c):
            j = idx[r, c]
            if j >= 0:   # unknown neighbor
                A[eq_i, j] -= 1.0
            else:        # known neighbor => rhs
                b[eq_i] += u[r, c]

        rr, cc = np.where(free)
        for r, c in zip(rr, cc):
            eq = idx[r, c]
            A[eq, eq] = 4.0
            add_neighbor(eq, r - 1, c)
            add_neighbor(eq, r + 1, c)
            add_neighbor(eq, r, c - 1)
            add_neighbor(eq, r, c + 1)

        sol, info = spla.cg(A.tocsr(), b, atol=0.0, rtol=1e-8, maxiter=3000)
        u2 = u.ravel()
        u2[free_flat] = sol
        return u2.reshape((ny, nx))

    except Exception:
        # ---------- fallback: Jacobi ----------
        u_old = u.copy()
        for _ in range(int(max_iter)):
            u_new = u_old.copy()

            avg4 = 0.25 * (
                u_old[:-2, 1:-1] + u_old[2:, 1:-1] +
                u_old[1:-1, :-2] + u_old[1:-1, 2:]
            )
            u_new[1:-1, 1:-1] = avg4

            # enforce Dirichlet constraints
            u_new[mask_lake] = 0.0
            u_new[0, :] = 1.0
            u_new[-1, :] = 1.0
            u_new[:, 0] = 1.0
            u_new[:, -1] = 1.0

            diff = np.nanmax(np.abs(u_new - u_old))
            u_old = u_new
            if diff < tol:
                break

        return u_old


def bilinear(F, ix0, ix1, iy0, iy1, wx, wy):
    """Bilinear resample of grid field F at the fractional indices."""
    f00 = F[iy0, ix0]
    f10 = F[iy0, ix1]
    f01 = F[iy1, ix0]
    f11 = F[iy1, ix1]
    return (
        (1 - wx) * (1 - wy) * f00 +
        (wx) * (1 - wy) * f10 +
        (1 - wx) * (wy) * f01 +
        (wx) * (wy) * f11
    )


def _downhill_target_vector(x, y, lake_poly_m, field, *, grid_res_m, domain_margin_m,
                            round_m=None):
    """
    Target direction at each (x,y): the unit vector down the gradient of a
    field around the lake. ``field(mask_lake, res)`` returns the field on a grid
    of ``grid_res_m`` that covers the points and the polygon with a margin.

    Returns:
      bearing_deg : (N,)
      tx, ty      : (N,) unit vector components (E,N) of t(x)
      ray_max_m   : scalar length long enough for ray casting across domain
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = x.size

    bearing = np.full(n, np.nan, dtype=float)
    tx_out = np.full(n, np.nan, dtype=float)
    ty_out = np.full(n, np.nan, dtype=float)

    if n == 0:
        return bearing, tx_out, ty_out, np.nan

    # Domain bounds: cover BOTH points and polygon bounds
    pxmin, pymin, pxmax, pymax = lake_poly_m.bounds
    xmin = np.nanmin([np.nanmin(x), pxmin])
    xmax = np.nanmax([np.nanmax(x), pxmax])
    ymin = np.nanmin([np.nanmin(y), pymin])
    ymax = np.nanmax([np.nanmax(y), pymax])

    span = max(xmax - xmin, ymax - ymin)
    if not np.isfinite(span) or span <= 0:
        return bearing, tx_out, ty_out, np.nan

    if domain_margin_m is None:
        domain_margin_m = max(1000.0, 0.10 * span)

    # Rounded outward to whole multiples of ``round_m``, the grid (and the lake
    # mask on it) does not move with sub-metre differences in the extreme
    # track points; the R twin builds the same grid from its own resampled
    # points.
    def outward(value, sign):
        value = value + sign * domain_margin_m
        if round_m is None:
            return value
        return (np.floor if sign < 0 else np.ceil)(value / round_m) * round_m

    xmin_d, xmax_d = outward(xmin, -1), outward(xmax, +1)
    ymin_d, ymax_d = outward(ymin, -1), outward(ymax, +1)

    res = float(grid_res_m)
    if res <= 0:
        raise ValueError("grid_res_m must be > 0")

    nx = int(np.ceil((xmax_d - xmin_d) / res)) + 1
    ny = int(np.ceil((ymax_d - ymin_d) / res)) + 1
    x_centers = xmin_d + np.arange(nx) * res
    y_centers = ymin_d + np.arange(ny) * res

    ray_max_m = float(np.hypot(xmax_d - xmin_d, ymax_d - ymin_d))

    mask_lake = polygon_mask_on_grid(lake_poly_m, x_centers, y_centers)
    u = field(mask_lake, res)

    du_dy, du_dx = np.gradient(u, res, res)
    tx = -du_dx
    ty = -du_dy
    norm = np.hypot(tx, ty)
    # np.where pre-evaluates both branches, so the guarded division briefly
    # hits 0/0 at the norm == 0 cells; the fallback value is already correct.
    with np.errstate(divide="ignore", invalid="ignore"):
        tx = np.where(norm > 0, tx / norm, np.nan)
        ty = np.where(norm > 0, ty / norm, np.nan)

    # Bilinear sample at points
    fx = (x - x_centers[0]) / res
    fy = (y - y_centers[0]) / res
    valid = (fx >= 0) & (fx <= (nx - 1)) & (fy >= 0) & (fy <= (ny - 1))
    if not np.any(valid):
        return bearing, tx_out, ty_out, ray_max_m

    fxv = fx[valid]
    fyv = fy[valid]
    ix0 = np.floor(fxv).astype(int)
    iy0 = np.floor(fyv).astype(int)
    ix1 = np.clip(ix0 + 1, 0, nx - 1)
    iy1 = np.clip(iy0 + 1, 0, ny - 1)
    wx = fxv - ix0
    wy = fyv - iy0

    tx_s = bilinear(tx, ix0, ix1, iy0, iy1, wx, wy)
    ty_s = bilinear(ty, ix0, ix1, iy0, iy1, wx, wy)

    nn = np.hypot(tx_s, ty_s)
    ok = np.isfinite(nn) & (nn > 0)
    tx_s = np.where(ok, tx_s / nn, np.nan)
    ty_s = np.where(ok, ty_s / nn, np.nan)

    tx_out[valid] = tx_s
    ty_out[valid] = ty_s

    b = np.full(tx_s.size, np.nan, dtype=float)
    b[ok] = bearing_deg_from_xy(tx_s[ok], ty_s[ok])
    bearing[valid] = b

    return bearing, tx_out, ty_out, ray_max_m


# -------------------------
# Harmonic target vector at points (bearing + unit tx/ty)
# -------------------------
def harmonic_target_vector_to_polygon(
    x: np.ndarray,
    y: np.ndarray,
    lake_poly_m,
    *,
    grid_res_m: float = 20.0,
    domain_margin_m: float | None = None,
    jacobi_tol: float = 1e-5,
):
    """
    Compute harmonic-field target direction at each (x,y):

      - Solve Laplace outside lake: lake=0, outer boundary=1
      - Target vector t(x) = -grad(u)/||grad(u)||
      - Bearing = atan2(t_x, t_y) in degrees from North clockwise

    Returns:
      bearing_deg : (N,)
      tx, ty      : (N,) unit vector components (E,N) of t(x)
      ray_max_m   : scalar length long enough for ray casting across domain
    """
    return _downhill_target_vector(
        x, y, lake_poly_m, lambda lake, res: solve_laplace_dirichlet(lake, tol=jacobi_tol),
        grid_res_m=grid_res_m, domain_margin_m=domain_margin_m)

# -------------------------
# NEW: Smoothed-distance target vector at points (bearing + unit tx/ty)
# -------------------------
def smoothed_distance_target_vector_to_polygon(
    x: np.ndarray,
    y: np.ndarray,
    lake_poly_m,
    *,
    grid_res_m: float = 20.0,
    domain_margin_m: float | None = None,
    smooth_sigma_pix: float = 3.0,
):
    """
    Compute a smooth "efficiency-like" target direction at each (x,y):

      - Build EDT distance-to-lake on a grid (meters)
      - Gaussian smooth the distance field (sigma_pix in grid cells)
      - Target vector t(x) = -grad(d_smooth)/||grad(d_smooth)||
      - Bearing = atan2(t_x, t_y) in degrees from North clockwise

    Returns:
      bearing_deg : (N,)
      tx, ty      : (N,) unit vector components (E,N) of t(x)
      ray_max_m   : scalar length long enough for ray casting across domain
    """
    from scipy.ndimage import distance_transform_edt, gaussian_filter

    def field(mask_lake, res):
        # EDT gives distance to nearest zero; we want zeros INSIDE lake => pass ~mask_lake
        dist = distance_transform_edt(~mask_lake, sampling=(res, res)).astype(float)
        dist[mask_lake] = 0.0
        return gaussian_filter(dist, sigma=float(smooth_sigma_pix), mode="nearest")

    return _downhill_target_vector(
        x, y, lake_poly_m, field, grid_res_m=grid_res_m, domain_margin_m=domain_margin_m,
        round_m=1000.0)

# -------------------------
# Average direction to the whole lake at points (bearing + unit tx/ty)
# -------------------------
def average_direction_target_vector_to_polygon(
    x: np.ndarray,
    y: np.ndarray,
    lake_poly_m,
    *,
    grid_res_m: float = 20.0,
):
    """
    Compute the average direction to the whole lake at each (x,y):

      - Cover the lake polygon with an even grid of points (grid_res_m apart)
      - Target vector t(x) = sum of the unit vectors from (x,y) to every
        grid point, normalised: the circular mean of the directions
      - Bearing = atan2(t_x, t_y) in degrees from North clockwise

    There is no nearest point to switch and no smoothing width. Far away the
    direction points at the middle of the lake.

    Returns:
      bearing_deg : (N,)
      tx, ty      : (N,) unit vector components (E,N) of t(x)
      ray_max_m   : scalar length long enough to cross the lake from any point
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    res = float(grid_res_m)
    if res <= 0:
        raise ValueError("grid_res_m must be > 0")

    # Whole multiples of the spacing, so the grid does not depend on the tracks.
    xmin, ymin, xmax, ymax = lake_poly_m.bounds
    gx = np.arange(np.floor(xmin / res), np.ceil(xmax / res) + 1) * res
    gy = np.arange(np.floor(ymin / res), np.ceil(ymax / res) + 1) * res
    rows, cols = np.nonzero(polygon_mask_on_grid(lake_poly_m, gx, gy))
    if rows.size == 0:
        raise ValueError(f"no grid point inside the lake at a spacing of {res:g} m")
    lake_x, lake_y = gx[cols], gy[rows]

    tx = np.full(x.size, np.nan)
    ty = np.full(x.size, np.nan)
    for i in np.flatnonzero(np.isfinite(x) & np.isfinite(y)):
        dx, dy = lake_x - x[i], lake_y - y[i]
        d = np.hypot(dx, dy)
        seen = d > 0
        sx, sy = np.sum(dx[seen] / d[seen]), np.sum(dy[seen] / d[seen])
        norm = np.hypot(sx, sy)
        if norm > 0:
            tx[i], ty[i] = sx / norm, sy / norm

    ok = np.isfinite(tx)
    bearing = np.full(x.size, np.nan)
    bearing[ok] = bearing_deg_from_xy(tx[ok], ty[ok])
    if not np.any(ok):
        return bearing, tx, ty, np.nan
    ray_max_m = float(np.hypot(max(x[ok].max(), xmax) - min(x[ok].min(), xmin),
                               max(y[ok].max(), ymax) - min(y[ok].min(), ymin)))
    return bearing, tx, ty, ray_max_m

# -------------------------
# Distance to FIRST lake intersection along a ray
# -------------------------
def distance_to_polygon_along_direction(
    x: np.ndarray,
    y: np.ndarray,
    tx: np.ndarray,
    ty: np.ndarray,
    lake_poly_m,
    *,
    ray_max_m: float,
):
    """
    For each point (x,y) and unit direction (tx,ty), compute the distance (meters)
    to the FIRST intersection of the ray with the lake polygon.

    Returns (N,) distances in meters (NaN if no intersection).
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    tx = np.asarray(tx, float)
    ty = np.asarray(ty, float)

    n = x.size
    out = np.full(n, np.nan, dtype=float)

    if n == 0 or not np.isfinite(ray_max_m) or ray_max_m <= 0:
        return out

    lake_prep = prep(lake_poly_m)

    def _collect_candidate_points(g):
        pts = []
        if g.is_empty:
            return pts
        gt = g.geom_type
        if gt == "Point":
            pts.append(g)
        elif gt == "MultiPoint":
            pts.extend(list(g.geoms))
        elif gt == "LineString":
            coords = list(g.coords)
            if coords:
                pts.append(Point(coords[0]))
                pts.append(Point(coords[-1]))
        elif gt == "MultiLineString":
            for part in g.geoms:
                coords = list(part.coords)
                if coords:
                    pts.append(Point(coords[0]))
                    pts.append(Point(coords[-1]))
        elif gt == "GeometryCollection":
            for part in g.geoms:
                pts.extend(_collect_candidate_points(part))
        else:
            for part in getattr(g, "geoms", []):
                pts.extend(_collect_candidate_points(part))
        return pts

    for i in range(n):
        if not (np.isfinite(x[i]) and np.isfinite(y[i]) and np.isfinite(tx[i]) and np.isfinite(ty[i])):
            continue
        if (tx[i] * tx[i] + ty[i] * ty[i]) < 1e-12:
            continue

        p0 = Point(float(x[i]), float(y[i]))

        # If already in/touching lake, set 0
        if lake_prep.contains(p0) or lake_poly_m.touches(p0):
            out[i] = 0.0
            continue

        p1 = (float(x[i] + tx[i] * ray_max_m), float(y[i] + ty[i] * ray_max_m))
        ray = LineString([(p0.x, p0.y), p1])

        inter = ray.intersection(lake_poly_m)
        if inter.is_empty:
            continue

        candidates = _collect_candidate_points(inter)
        if not candidates:
            continue

        best_s = np.inf
        for pt in candidates:
            s = (pt.x - p0.x) * tx[i] + (pt.y - p0.y) * ty[i]
            if s >= -1e-6 and s < best_s:
                best_s = s

        if np.isfinite(best_s):
            out[i] = float(max(0.0, best_s))

    return out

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
    lake_jacobi_tol: float = 1e-5,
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
    lake_boundary_m = lake_poly_m.boundary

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

    # distance to roost
    dx_r = df["x_m"].to_numpy() - ROOST_X
    dy_r = df["y_m"].to_numpy() - ROOST_Y
    df["dist_to_roost_m"] = np.hypot(dx_r, dy_r)

    # true Euclidean distance to shoreline
    df["dist_to_lake_m"] = pts_m.distance(lake_boundary_m).to_numpy()

    # ---- choose lake target field ----
    field = str(lake_field).strip().lower()
    if field in ("harmonic", "laplace", "potential"):
        bearing_to_lake, lake_tx, lake_ty, ray_max_m = harmonic_target_vector_to_polygon(
            df["x_m"].to_numpy(),
            df["y_m"].to_numpy(),
            lake_poly_m,
            grid_res_m=lake_grid_res_m,
            domain_margin_m=lake_domain_margin_m,
            jacobi_tol=lake_jacobi_tol,
        )
    elif field in ("smoothed_distance", "smoothed", "edt", "distance"):
        bearing_to_lake, lake_tx, lake_ty, ray_max_m = smoothed_distance_target_vector_to_polygon(
            df["x_m"].to_numpy(),
            df["y_m"].to_numpy(),
            lake_poly_m,
            grid_res_m=lake_grid_res_m,
            domain_margin_m=lake_domain_margin_m,
            smooth_sigma_pix=lake_smooth_sigma_pix,
        )
    elif field == "average_direction":
        bearing_to_lake, lake_tx, lake_ty, ray_max_m = average_direction_target_vector_to_polygon(
            df["x_m"].to_numpy(),
            df["y_m"].to_numpy(),
            lake_poly_m,
            grid_res_m=lake_grid_res_m,
        )
    else:
        raise ValueError("lake_field must be one of "
                         "{'harmonic','smoothed_distance','average_direction'}")

    # distance to lake along chosen field ray
    df["dist_to_lake_grad_m"] = distance_to_polygon_along_direction(
        df["x_m"].to_numpy(),
        df["y_m"].to_numpy(),
        lake_tx,
        lake_ty,
        lake_poly_m,
        ray_max_m=ray_max_m,
    )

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

    # bearing to roost (point)
    to_roost_dx = ROOST_X - df["x_m"].to_numpy()
    to_roost_dy = ROOST_Y - df["y_m"].to_numpy()
    bearing_to_roost = bearing_deg_from_xy(to_roost_dx, to_roost_dy)

    # bearing to dest per row
    df["bearing_to_dest_deg"] = np.where(
        df["dest"].eq("Home"),
        bearing_to_roost,
        np.where(df["dest"].eq("Agamon"), bearing_to_lake, np.nan)
    )

    # angle error (circular, centered at 0)
    df["flightAngDiffDest_deg"] = wrap_deg(df["step_bearing_deg"] - df["bearing_to_dest_deg"])
    df["flightAngDiffDest_rad"] = np.deg2rad(df["flightAngDiffDest_deg"])

    return df
