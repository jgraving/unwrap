"""Draft of the zebra figure panel b (pose data -> features); WIP, see the tracking issue.

Usage: python notebooks/zebra_group_escape/step_panel_draft.py OUT [DATA_ROOT]
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle, Arc
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from zebra_group_escape import data, plots
from unwrap.datasets import load_zebra_group_escape_postures, load_zebra_group_escape_raw

plt.rcParams.update({"font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42})
ROOT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path.home() / ".cache" / "unwrap-data"
OBS, FOCAL, FRAME, K = "observation088", "observation088-5", 13100, 3
out = sys.argv[1]

# --- the same arrays as data.build_zebra_step_table ------------------------
tracks = data.grevys_tracks(OBS, ROOT)
idx = [int(t.rsplit("-", 1)[1]) for t in tracks]
pos = load_zebra_group_escape_postures(ROOT, observation=OBS, tracks=idx)
pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
pos = pos[np.isfinite(pos["kp0_x"]) & np.isfinite(pos["kp0_y"])]
last = min(int(pos["frame"].max()), int(data.FRAME_MAX))
pos, glitches = data.mask_glitches(pos[pos["frame"] <= last])
pos = data.smooth_positions(pos, data.SMOOTH_FRAMES)
n_frames = last + 1
positions = data._frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)
raw = load_zebra_group_escape_raw(ROOT, sort=False, tracks=tracks)
bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
raw = raw[~pd.MultiIndex.from_arrays([raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
bearings = data._frame_grid(raw, ["b"], tracks, n_frames)[..., 0]

steps = data.build_zebra_step_table(observations=(OBS,), data_root=ROOT)
step = steps[(steps.Track == FOCAL) & (steps.FrameStart <= FRAME) & (steps.FrameEnd >= FRAME)].iloc[0]
a, b = int(step.FrameStart), int(step.FrameEnd)
t = tracks.index(FOCAL)
others = np.array([j for j in range(len(tracks)) if j != t])
d = np.sqrt(((positions[others, a:b + 1] - positions[t, a:b + 1][None]) ** 2).sum(-1))
ok = np.isfinite(d)
logd = np.where(ok, np.log(np.maximum(d, data.DISTANCE_CLIP_M)), 0.0)
mean_logd = logd.sum(1) / np.maximum(ok.sum(1), 1)
mean_logd[ok.sum(1) == 0] = np.inf
order = others[np.argsort(mean_logd, kind="stable")]
nb = order[:K]
c = np.array([np.nansum(np.cos(bearings[j, a:b + 1])) for j in nb])
s = np.array([np.nansum(np.sin(bearings[j, a:b + 1])) for j in nb])
nb_dir = np.arctan2(s, c)                       # compass, each neighbor's mean orientation
mx, my = np.mean(np.sin(nb_dir)), np.mean(np.cos(nb_dir))
group_dir, align = np.arctan2(mx, my), np.hypot(mx, my)
print("check", group_dir, step.GroupHeading, align, step.GroupAlignment)
dist_k = np.exp((logd[np.argsort(mean_logd, kind="stable")[:K]].sum(0) / K).mean())
print("dist", dist_k, step.GroupDistance)
nb_names = [tracks[j] for j in nb]
print(nb_names, [round(float(np.exp(mean_logd[np.searchsorted(others, j)])), 2) for j in nb])

# --- image and postures -------------------------------------------------------
folder = ROOT / "zebra_panel_a"
ext = json.loads((folder / "extents.json").read_text())["088-5_f13100.jpg"]["extent"]
img = np.asarray(Image.open(folder / "088-5_f13100.jpg"))
post = pd.read_parquet(folder / "postures_observation088.parquet")
now = {r.track_number: np.array([[getattr(r, f"kp{k}_x"), getattr(r, f"kp{k}_y")] for k in range(10)])
       for r in post[post.frame == FRAME].itertuples()}
SK = ((1, 2), (2, 3), (3, 4), (3, 5), (8, 6), (8, 7), (8, 9), (3, 8))

def compass_vec(th):
    return np.array([np.sin(th), np.cos(th)])

def arrow(ax, p, q, color, lw=1.0, ls="-", z=6, scale=6, style="-|>"):
    ax.add_patch(FancyArrowPatch(tuple(p), tuple(q), arrowstyle=style, mutation_scale=scale,
                                 color=color, lw=lw, ls=ls, shrinkA=0, shrinkB=0, zorder=z))

NB_C = plots.PRE_COLOR
BLUE = plots.ESTIMATE_COLOR
W, H = 3.33, 2.0
fig = plt.figure(figsize=(W, H))
P = positions[:, FRAME]
# Drawn at each body's midpoint (shoulders and hips) in the frame, so the marks
# sit on the animals; the tracked centre (kp0) the values use is within 0.3 m.
MID = {j: (now[tracks[j]][4] + now[tracks[j]][5] + now[tracks[j]][6] + now[tracks[j]][7]) / 4
       for j in list(nb) + [t]}
cx, cy = np.mean(P[np.r_[t, nb]], axis=0)


FADED = (0.45 * img.astype(float) + 0.55 * 255).astype(np.uint8)


def tile(rect, half, title, faded=True):
    ax = fig.add_axes(rect)
    ax.imshow(FADED if faded else img, extent=ext, origin="upper", interpolation="lanczos", zorder=0)
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_linewidth(0.5)
    ax.set_title(title, fontsize=6, pad=2)
    return ax


def skeletons(ax, hi=True, lw=0.7):
    for tr, kp in now.items():
        col = "white" if tr == FOCAL else NB_C if (hi and tr in nb_names) else "0.85"
        w = lw * (1.3 if tr == FOCAL else 1.0)
        for i, j in SK:
            ax.plot(*kp[[i, j]].T, color="black", lw=w + 0.8, alpha=0.5, solid_capstyle="round", zorder=3)
            ax.plot(*kp[[i, j]].T, color=col, lw=w, solid_capstyle="round", zorder=3.1)


def label(ax, text, color="white", y=0.05):
    ax.text(0.04, y, text, transform=ax.transAxes, color=color, fontsize=5.5,
            ha="left", va="bottom", weight="bold", zorder=10,
            bbox=dict(boxstyle="round,pad=0.15", fc=(0, 0, 0, 0.45), lw=0))


# left: pose data, the focal and its 3 nearest of 17
big = 1.25  # inches
axp = tile([0.0, (H - big - 0.15) / H / 2, big / W, big / H], 4.5, "Pose data", faded=False)
skeletons(axp, hi=True, lw=0.6)
# the focal trajectory over the step (white), from its start (dot)
for j, col in [(t, "white")]:
    tr_ = positions[j, a:b + 1]
    axp.plot(*tr_.T, color="black", lw=1.6, alpha=0.5, solid_capstyle="round", zorder=4.4)
    axp.plot(*tr_.T, color=col, lw=0.9, solid_capstyle="round", zorder=4.5)
    axp.plot(*tr_[0], "o", ms=1.8, color=col, mec="black", mew=0.3, zorder=4.6)
arrow(axp, path0 := positions[t, a], positions[t, b], BLUE, lw=1.1, z=4.8, scale=8)
label(axp, "3 nearest", NB_C)
axp.plot([cx + 1.9, cx + 3.9], [cy - 3.9] * 2, color="white", lw=1.2, solid_capstyle="butt", zorder=9)
axp.text(cx + 2.9, cy - 3.6, "2 m", color="white", fontsize=5, ha="center", va="bottom", zorder=9)

# arrow from data to features
fig.add_artist(FancyArrowPatch((big / W + 0.012, 0.47), (big / W + 0.075, 0.47), transform=fig.transFigure,
                               arrowstyle="-|>", mutation_scale=7, color="0.3", lw=0.8))

# right: four features, zoomed on the cluster
sz = 0.82
x0 = big / W + 0.09
xs = [x0, x0 + (sz + 0.06) / W]
ys = [(H - 0.12 - sz) / H, (H - 0.12 - 2 * sz - 0.17) / H]
half = 2.6
path = positions[t, a:b + 1]

# speed: the 5 m step of the focal, the displacement of each neighbor over it
ax = tile([xs[0], ys[0], sz / W, sz / H], half, "Speed")
step_vec = path[-1] - path[0]
arrow(ax, MID[t] - 0.5 * step_vec, MID[t] + 0.5 * step_vec, BLUE, lw=1.1, z=7, scale=9)
label(ax, f"{step.Speed:.1f} m/s", "#56b4e9", y=0.19)
label(ax, f"{step.NeighborSpeed:.1f} m/s", NB_C)

# distance: geometric mean to the 3 nearest
ax = tile([xs[1], ys[0], sz / W, sz / H], half, "Neighbor distance")
for j in nb:
    ax.plot(*np.array([MID[t], MID[j]]).T, color=NB_C, lw=1.0, ls=(0, (2, 1)), zorder=6)
    ax.plot(*MID[j], "o", ms=2, color=NB_C, zorder=7)
ax.plot(*MID[t], "o", ms=2.2, color="white", zorder=7)
label(ax, f"{step.GroupDistance:.1f} m")

# alignment: each neighbor's mean orientation over the step
ax = tile([xs[0], ys[1], sz / W, sz / H], half, "Neighbor alignment")
for j, th in zip(nb, nb_dir):
    kp = now[tracks[j]]
    hips = (kp[6] + kp[7]) / 2
    L = float(np.hypot(*(kp[1] - hips)))      # hips to snout
    # faint: the orientation in every 6th frame of the step; arrow: their mean
    for fr in range(a, b + 1, 6):
        if np.isfinite(bearings[j, fr]):
            ax.plot(*np.array([hips, hips + L * compass_vec(bearings[j, fr])]).T,
                    color=NB_C, lw=0.5, alpha=0.4, solid_capstyle="round", zorder=6)
    arrow(ax, hips, hips + L * compass_vec(th), NB_C, lw=1.0, z=7, scale=8)
label(ax, f"R = {step.GroupAlignment:.2f}")

# heading: the step direction from the neighbor direction
ax = tile([xs[1], ys[1], sz / W, sz / H], half, "Relative heading")
o = MID[t] - 0.5 * step_vec
arrow(ax, o, o + 5.0 * compass_vec(group_dir), NB_C, lw=0.9, ls=(0, (2.5, 1.2)), z=6.5, scale=8)
arrow(ax, o, o + step_vec, BLUE, lw=1.1, z=7, scale=9)
label(ax, f"θ = {np.degrees(step.RelHeading):+.0f}°".replace("-", "−"))

fig.savefig(out + ".png", dpi=300)
fig.savefig(out + ".pdf")
