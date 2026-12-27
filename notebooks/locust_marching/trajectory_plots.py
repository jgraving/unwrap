"""The locusts' paths and mean step vectors, and the drawings of the stimulus."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from unwrap import plots
from unwrap.vonmises import concentration_from_resultant_length

from .data import STEP_LENGTH
from .plot_common import _save, cell_color, color_key_axes


def sorted_unique(series):
    """The values of ``series`` without missing ones, sorted as numbers if possible."""
    vals = series.dropna().unique().tolist()
    try:
        return sorted(vals, key=float)
    except Exception:
        return sorted(vals)


def nice_ceil(v):
    """A round axis limit (1, 2, 2.5 or 5 times a power of ten) about 10% above ``v``."""
    if v <= 0:
        return 1.0
    v = v * 1.10
    exp = np.floor(np.log10(v))
    frac = v / (10 ** exp)
    for nice in (1.0, 2.0, 2.5, 5.0, 10.0):
        if frac <= nice:
            return nice * (10 ** exp)
    return 10.0 * (10 ** exp)


#: The drawings use this order for headings that are all the same, because the
#: concentration of a von Mises distribution grows without limit as order nears 1.
MAX_ORDER = 1.0 - 1e-6


# ---------------------------------------------------------------------------
# Trajectories per animal, one panel per (order, density) condition,
# colored by the shared 2D purple map; 0-deg stimulus line in each panel.
# ---------------------------------------------------------------------------
def plot_trajectory_grid(merged_df, *, save=True,
                         save_path="figures/locust/trajectories_order_by_density_grid.pdf"):
    """Per-animal re-discretized paths, one panel per (order, density)
    condition (the first data figure of the notebook)."""
    XLIM = (-8, 8)
    YLIM = (-8, 8)
    # subplot ordering (top->bottom, left->right)
    orders = sorted_unique(merged_df["order"])     # low at top, high at bottom
    densities = sorted_unique(merged_df["density"])  # low at left, high at right
    print("Sorted orders:", orders)
    print("Sorted densities:", densities)

    n_rows = len(orders)
    n_cols = len(densities)

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(n_cols * 1.4 + 1.0, n_rows * 1.4),
        dpi=plots.DEFAULT_DISPLAY_DPI, squeeze=False,
    )

    for r, o in enumerate(orders):
        for c, d in enumerate(densities):
            ax = axes[r, c]
            df_sub = merged_df.loc[(merged_df["order"] == o) & (merged_df["density"] == d)]
            col = cell_color(r, c, n_rows, n_cols)

            ax.set_xlim(*XLIM)
            ax.set_ylim(*YLIM)
            ax.set_xticks([-8, 0, 8])
            ax.set_yticks([-8, 0, 8])
            ax.set_aspect("equal")
            plots.despine(ax)
            ax.set_title(f"Density = {d}\nOrder = {o}", fontsize=8, pad=2)

            if df_sub.empty:
                ax.text(0.5, 0.5, "no data", ha="center", va="center",
                        transform=ax.transAxes, alpha=0.6)
                ax.plot([0, XLIM[1]], [0, 0], color="black", linewidth=1.0, zorder=10)
                continue

            for _, grp in df_sub.groupby("fname", sort=False):
                ax.plot(grp["X"].values, grp["Y"].values,
                        color=col, linewidth=0.8, alpha=0.75, zorder=2)

            ax.plot([0, XLIM[1]], [0, 0], color="black", linewidth=1.0, zorder=10)

    fig.tight_layout(rect=[0.0, 0.0, 0.86, 1.0])
    color_key_axes(fig, n_rows, n_cols, x=0.88, size=0.12)

    _save(fig, save, save_path)
    plt.show()


# ---------------------------------------------------------------------------
# Mean displacement vector per individual, one panel per (order, density)
# condition, in step-length units (r = 1 = one step).
# ---------------------------------------------------------------------------
def plot_mean_vector_grid(merged_df, *, save=True,
                          save_path="figures/locust/mean_vectors_order_by_density_grid.pdf"):
    """Each animal's mean resultant step vector as a ray from the origin
    inside a unit circle (the second data figure of the notebook)."""
    SCALE = 1 / STEP_LENGTH

    means_df = (
        merged_df
        .groupby(["order", "density", "fname"], as_index=False)[["dX", "dY"]]
        .mean()
    )
    if means_df.empty:
        raise RuntimeError("No mean vectors found. Check that merged_df has dX/dY and is not empty.")

    orders = sorted_unique(means_df["order"])     # ascending: low at top, high at bottom
    densities = sorted_unique(means_df["density"])  # ascending: low at left, high at right
    n_rows = len(orders)
    n_cols = len(densities)

    max_abs_component = float(np.max(np.abs(means_df[["dX", "dY"]].to_numpy())))
    L = nice_ceil(max_abs_component * SCALE)
    L = max(L, 1.15)
    XLIM = (-L, L)
    YLIM = (-L, L)

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(n_cols * 1.25 + 1.0, n_rows * 1.25),
        dpi=plots.DEFAULT_DISPLAY_DPI, squeeze=False,
    )

    theta = np.linspace(0, 2 * np.pi, 256)
    circ_x = np.cos(theta)
    circ_y = np.sin(theta)

    for r, o in enumerate(orders):
        for c, d in enumerate(densities):
            ax = axes[r, c]
            panel = means_df[(means_df["order"] == o) & (means_df["density"] == d)]
            col = cell_color(r, c, n_rows, n_cols)

            ax.set_xlim(*XLIM)
            ax.set_ylim(*YLIM)
            ax.set_aspect("equal", "box")
            ax.set_xticks([])
            ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            ax.set_title(f"Density = {d}\nOrder = {o}", fontsize=8, pad=2)
            ax.plot(circ_x, circ_y, color="black", linewidth=0.8, zorder=1)

            if panel.empty:
                ax.text(0.5, 0.5, "no data", ha="center", va="center",
                        transform=ax.transAxes, alpha=0.6)
                ax.plot([0, 1], [0, 0], color="black", linewidth=0.9, zorder=10)
                continue

            for row in panel.itertuples(index=False):
                U = float(row.dX) * SCALE
                V = float(row.dY) * SCALE
                ax.plot([0.0, U], [0.0, V],
                        linewidth=1.1, alpha=0.80, color=col, zorder=3)

            ax.plot(0, 0, ".", ms=2, color="k", zorder=4)
            ax.plot([0, 1], [0, 0], color="black", linewidth=0.9, zorder=10)
            ax.plot([0.96, 1.02], [0.0, 0.0], color="black", lw=1.0, zorder=10,
                    solid_capstyle="round")

    fig.tight_layout(rect=[0.0, 0.0, 0.86, 1.0])
    color_key_axes(fig, n_rows, n_cols, x=0.88, size=0.12)

    _save(fig, save, save_path)
    plt.show()


# ---------------------------------------------------------------------------
# Synthetic schematic — per row, DENSITY dots (left, Reds) and ORDER
# trajectories (right, Purples). Self-contained illustration.
# ---------------------------------------------------------------------------
def plot_order_density_trajectories(*, save=True,
                                    save_path="figures/locust/order_density_trajectories.pdf"):
    """Synthetic schematic of the two stimulus parameters: per row, the
    density (left, Reds) and the order (right, Purples) motion field."""
    mpl.rcParams.update({
        "font.size": 7,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "font.family": "Arial",
    })
    # largest at the top
    orders = np.array([1.0, 0.8, 0.6, 0.4, 0.2, 0.0])
    densities = np.array([64, 32, 16, 8, 4, 1])

    n_rows = len(orders)
    n_cols = 2

    rng = np.random.default_rng(123)
    cmap_density = plt.cm.Reds
    cmap_order = plt.cm.Purples

    dens_levels = np.sort(np.unique(densities))
    order_levels = np.sort(np.unique(orders))
    cmap_min, cmap_max = 0.45, 0.95
    dens_pos = np.linspace(cmap_min, cmap_max, len(dens_levels))
    order_pos = np.linspace(cmap_min, cmap_max, len(order_levels))
    dens_color_map = {d: cmap_density(dens_pos[i]) for i, d in enumerate(dens_levels)}
    order_color_map = {o: cmap_order(order_pos[i]) for i, o in enumerate(order_levels)}

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(1.0, 3.0),
        dpi=plots.DEFAULT_DISPLAY_DPI, squeeze=False,
    )

    XLIM = (0.0, 1.0)
    YLIM = (0.0, 1.0)
    n_traj, n_steps, step_L = 12, 100, 0.04

    for row, (order, dens) in enumerate(zip(orders, densities)):
        # LEFT: density dots (Reds)
        ax_dens = axes[row, 0]
        n = int(dens)
        dot_col = dens_color_map[dens]
        if n == 1:
            xs = np.array([0.5]); ys = np.array([0.5])
        elif n == 4:
            xs, ys = np.meshgrid([0.25, 0.75], [0.25, 0.75])
            xs = xs.ravel(); ys = ys.ravel()
        else:
            n_side = int(np.ceil(np.sqrt(n)))
            xs, ys = np.meshgrid(np.linspace(0.1, 0.9, n_side),
                                 np.linspace(0.1, 0.9, n_side))
            xs = xs.ravel()[:n]; ys = ys.ravel()[:n]
        jitter_scale = 0.025
        xs = np.clip(xs + rng.normal(0, jitter_scale, size=xs.size), 0.075, 0.925)
        ys = np.clip(ys + rng.normal(0, jitter_scale, size=ys.size), 0.075, 0.925)

        ax_dens.scatter(xs, ys, s=1, color=dot_col)
        ax_dens.set_xlim(*XLIM)
        ax_dens.set_ylim(*YLIM)
        ax_dens.set_aspect("equal", "box")
        ax_dens.set_xticks([])
        ax_dens.set_yticks([])
        ax_dens.text(-0.08, 0.5, f"{dens:.0f}", ha="right", va="center",
                     transform=ax_dens.transAxes)

        # RIGHT: trajectories (Purples)
        ax_traj = axes[row, 1]
        kappa = concentration_from_resultant_length(min(order, MAX_ORDER))
        traj_col = order_color_map[order]
        if order == 0.0:
            x0 = rng.uniform(0.1, 0.9, size=n_traj)
            y0 = rng.uniform(0.1, 0.9, size=n_traj)
        else:
            x0 = np.full(n_traj, 0.05)
            y0 = np.linspace(0.15, 0.85, n_traj)

        for i in range(n_traj):
            if order == 1.0:
                angles = np.zeros(n_steps)
            else:
                angles = rng.vonmises(mu=0.0, kappa=kappa, size=n_steps)
            dx = step_L * np.cos(angles)
            dy = step_L * np.sin(angles)
            xs = np.concatenate([[x0[i]], x0[i] + np.cumsum(dx)])
            ys = np.concatenate([[y0[i]], y0[i] + np.cumsum(dy)])
            ax_traj.plot(xs, ys, color=traj_col, linewidth=0.7)

        ax_traj.set_xlim(*XLIM)
        ax_traj.set_ylim(*YLIM)
        ax_traj.set_aspect("equal", "box")
        ax_traj.set_xticks([])
        ax_traj.set_yticks([])
        ax_traj.text(1.08, 0.5, f"{order:.1f}", ha="left", va="center",
                     transform=ax_traj.transAxes)

    _save(fig, save, save_path)
    plt.show()


# ---------------------------------------------------------------------------
# Synthetic 6x6 grid — n_traj == density trajectories per panel, colored by
# the shared 2D purple map; 2D key on the right.
# ---------------------------------------------------------------------------
def plot_order_density_pairwise_trajectories(*, save=True,
                                             save_path="figures/locust/order_density_pairwise_trajectories_only.pdf"):
    """Synthetic 6x6 order–density grid (n_traj == density per panel),
    colored by the shared 2D purple map, with the color key on the right."""
    mpl.rcParams.update({
        "font.size": 7,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "font.family": "Arial",
    })
    orders = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    densities = np.array([1, 4, 8, 16, 32, 64])

    n_rows = len(orders)
    n_cols = len(densities)
    n_steps, step_L, seed = 60, 0.04, 123

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(6.0 + 1.0, 6.0),
        dpi=plots.DEFAULT_DISPLAY_DPI, squeeze=False,
    )
    XLIM = (0.0, 1.0)
    YLIM = (0.0, 1.0)

    for r, order in enumerate(orders):
        for c, dens in enumerate(densities):
            ax = axes[r, c]
            cell_rng = np.random.default_rng(seed + 1000 * r + 10 * c)
            n_traj = int(dens)
            kappa = concentration_from_resultant_length(min(order, MAX_ORDER))
            col = cell_color(r, c, n_rows, n_cols)

            if order == 0.0:
                x0 = cell_rng.uniform(0.10, 0.90, size=n_traj)
                y0 = cell_rng.uniform(0.10, 0.90, size=n_traj)
            else:
                x0 = np.full(n_traj, 0.0)
                if n_traj == 1:
                    y0 = np.array([0.5])
                else:
                    y0 = np.linspace(0.05, 0.95, n_traj)

            lw = 0.30 if n_traj >= 16 else 0.55
            for i in range(n_traj):
                if order == 1.0:
                    angles = np.zeros(n_steps)
                else:
                    angles = cell_rng.vonmises(mu=0.0, kappa=kappa, size=n_steps)
                dx = step_L * np.cos(angles)
                dy = step_L * np.sin(angles)
                xs = np.concatenate([[x0[i]], x0[i] + np.cumsum(dx)])
                ys = np.concatenate([[y0[i]], y0[i] + np.cumsum(dy)])
                ax.plot(xs, ys, color=col, linewidth=lw, alpha=0.85)

            ax.set_xlim(*XLIM)
            ax.set_ylim(*YLIM)
            ax.set_aspect("equal", "box")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("black")
            if c == 0:
                ax.text(-0.20, 0.5, f"{order:.1f}", ha="right", va="center",
                        transform=ax.transAxes)
            if r == 0:
                ax.set_title(f"{dens:.0f}", pad=3)

    fig.text(0.5, 0.95, "Density (m$^{-2}$)", ha="center", va="top")
    fig.text(0.07, 0.5, "Order", ha="left", va="center", rotation=90)
    color_key_axes(fig, n_rows, n_cols, x=0.95, size=0.13)

    _save(fig, save, save_path)
    plt.show()
