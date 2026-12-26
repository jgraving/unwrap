"""Directedness curves of the bats (issue #142): the curve builders
``population_curve_kernel_per_tag`` and ``tag_curves_kernel_by_treatment``, and
the Python and R agreement of the curves. The step scores are averaged in
equal-width bins, and smoothed first only if ``window`` is above 1
(``unwrap.segmentation.smooth_scores``, tested in ``tests/test_segmentation.py``).

The module skips when the imports of ``bat_homing.posthoc`` are absent.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("arviz")
pytest.importorskip("joblib")
pytest.importorskip("tqdm")
pytest.importorskip("matplotlib")

_REPO_ROOT = Path(__file__).resolve().parents[1]
_NOTEBOOKS = _REPO_ROOT / "notebooks"
# posthoc re-exports its topic modules (relative imports), so it is imported
# as part of the bat_homing package.
sys.path.insert(0, str(_NOTEBOOKS))
from bat_homing import posthoc as ph  # noqa: E402


# ---------------------------------------------------------------------------
# Curve builders: single smoother, binning semantics, masks
# ---------------------------------------------------------------------------

def _synthetic_tracks(n_tags=6, n_steps=40, n_draws=30, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(n_tags):
        treat = (t % 4) + 1
        for s in range(n_steps):
            rows.append({
                "tag": f"tag{t}",
                "treatment": treat,
                "gap_before": 1 if (s == 20) else 0,
                "dist_to_dest_grad_m": float(1000 - s * 10 + rng.normal(0, 5)),
                "flightAngDiffDest_deg": float(rng.normal(0, 40)),
            })
    df = pd.DataFrame(rows)
    df["treatment"] = df["treatment"].astype("category")
    evi = np.clip(0.5 + 0.3 * rng.standard_normal((n_draws, len(df))), 0, 1)
    return df, evi


@pytest.mark.parametrize("x_kind", ["distance", "steps_from_end"])
def test_population_min_two_rule_and_ranges(x_kind):
    df, evi = _synthetic_tracks()
    kwargs = dict(window=10, hdi_prob=0.90, min_tags_at_x=2)
    if x_kind == "distance":
        kwargs["dist_col"] = "dist_to_dest_grad_m"
    else:
        kwargs.update(last_n_steps=110, steps_x_units="m", step_length_m=60.0)
    levels, out = ph.population_curve_kernel_per_tag(df, evi, x_kind=x_kind,
                                                     **kwargs)
    assert set(levels) <= {1, 2, 3, 4}
    for t in levels:
        b = out[t]
        assert b["window"] == 10
        g = len(b["x_mid"])
        assert len(b["mean"]) == g and len(b["lo"]) == g and len(b["hi"]) == g
        support = b["n_tags_by_x"] >= 2
        shown = np.isfinite(b["mean"])
        assert np.array_equal(shown, support & np.isfinite(b["mean"]))
        fin = np.isfinite(b["mean"])
        assert np.all((b["lo"][fin] >= 0) & (b["hi"][fin] <= 1))
        assert np.all(b["lo"][fin] <= b["mean"][fin])
        assert np.all(b["mean"][fin] <= b["hi"][fin])


@pytest.mark.parametrize("x_kind", ["distance", "steps_from_end"])
def test_tag_curves_masking_and_ranges(x_kind):
    df, evi = _synthetic_tracks()
    kwargs = dict(window=10, hdi_prob=0.90)
    if x_kind == "distance":
        kwargs["dist_col"] = "dist_to_dest_grad_m"
    else:
        kwargs.update(last_n_steps=110, steps_x_units="m", step_length_m=60.0)
    levels, out = ph.tag_curves_kernel_by_treatment(df, evi, x_kind=x_kind,
                                                    **kwargs)
    for t in levels:
        b = out[t]
        g = len(b["x_mid"])
        for tg, s in b["tags"].items():
            assert len(s["mean"]) == g
            occ = np.isfinite(s["mean"])
            if occ.any():
                # Bin-start labels sit at most one bin below the tag's first
                # step; nothing appears beyond the observed range.
                bw = b.get("bin_width_m", 0.0)
                assert b["x_mid"][occ].min() >= s["x_min"] - bw - 1e-9
                assert b["x_mid"][occ].max() <= s["x_max"] + 1e-9


def test_engine_w1_equals_plain_bin_means():
    """Through the engine, W=1 (raw scores) must equal plain equal-animal
    per-draw bin means -- the smoother is the only thing that ever touches
    the scores."""
    df, evi = _synthetic_tracks(n_tags=4, n_steps=30, n_draws=12, seed=11)
    levels, out = ph.population_curve_kernel_per_tag(
        df, evi, x_kind="steps_from_end", last_n_steps=110,
        steps_x_units="m", step_length_m=60.0, hdi_prob=0.90,
        min_tags_at_x=1)
    assert out[1]["window"] == 1  # the default
    bw = 60.0
    for t in levels:
        b = out[t]
        sub_all = df[df["treatment"] == t]
        xg = b["x_mid"]
        # recompute per-draw equal-animal bin means by hand
        per_tag = {}
        for tag, sub in sub_all.groupby("tag", sort=False):
            xs = -(len(sub) - 1 - np.arange(len(sub))) * bw
            per_tag[tag] = (xs, evi[:, sub.index.to_numpy()])
        for gi, xc in enumerate(xg):
            contributions = []
            for xs, draws_mat in per_tag.values():
                sel = (np.abs(xs - xc) < bw / 2 + 1e-9)
                if sel.any():
                    contributions.append(draws_mat[:, sel].mean(axis=1))
            if not contributions:
                assert not np.isfinite(b["mean"][gi])
                continue
            pooled = np.mean(contributions, axis=0)  # per-draw equal-animal
            if len(contributions) >= 1:
                assert np.isclose(b["mean"][gi], pooled.mean(), atol=1e-9)


def test_binning_no_bridging_across_unsupported_ranges():
    """A distance band with no steps stays NaN even inside a tag's overall
    x-range: binning fills nothing, so tracking-gap regions are not
    bridged."""
    rows, scores = [], []
    n_draws = 8
    for s in range(20):  # near segment 0..900 m
        rows.append(dict(tag="a", treatment=1, gap_before=0,
                         dist_to_dest_grad_m=float(900 - 45 * s)))
    for s in range(20):  # far segment 2100..3000 m -- nothing between
        rows.append(dict(tag="a", treatment=1, gap_before=0,
                         dist_to_dest_grad_m=float(3000 - 45 * s)))
    for s in range(20):
        rows.append(dict(tag="b", treatment=1, gap_before=0,
                         dist_to_dest_grad_m=float(900 - 45 * s)))
        rows.append(dict(tag="b", treatment=1, gap_before=0,
                         dist_to_dest_grad_m=float(3000 - 45 * s)))
    df = pd.DataFrame(rows)
    df["treatment"] = df["treatment"].astype("category")
    evi = np.full((n_draws, len(df)), 0.6)
    levels, out = ph.tag_curves_kernel_by_treatment(
        df, evi, x_kind="distance", dist_col="dist_to_dest_grad_m",
        window=5, hdi_prob=0.90)
    b = out[1]["tags"]["a"]
    xg = out[1]["x_mid"]
    hole = (xg >= 1000) & (xg <= 1750)   # bins between the two recorded bands
    assert hole.any()
    assert np.all(np.isnan(b["mean"][hole]))


def test_repeated_nonmonotone_distances_are_aggregated():
    """The same x visited twice (out-and-back) contributes both smoothed
    steps to that bin's per-draw mean."""
    # step x: 300, 200, 100, 200, 300 (away-facing return) with constant
    # per-draw scores of 0.2 on the outbound and 0.8 on the return steps.
    xs = [300.0, 200.0, 100.0, 200.0, 300.0]
    vals = [0.2, 0.2, 0.2, 0.8, 0.8]
    rows = [dict(tag="a", treatment=1, gap_before=0, dist_to_dest_grad_m=x)
            for x in xs]
    df = pd.DataFrame(rows)
    df["treatment"] = df["treatment"].astype("category")
    evi = np.tile(np.array(vals), (4, 1))  # one draw replicated x4
    _, out = ph.population_curve_kernel_per_tag(
        df, evi, x_kind="distance", dist_col="dist_to_dest_grad_m",
        window=1, bin_width_m=100.0, hdi_prob=0.90, min_tags_at_x=1)
    b = out[1]
    # W=1: bin x=200 holds steps with values 0.2 and 0.8 -> mean 0.5
    gi = int(np.argmin(np.abs(b["x_mid"] - 200.0)))
    assert np.isclose(b["mean"][gi], 0.5)


def test_history_spans_the_plotting_range_boundary():
    """steps_from_end truncation must not shorten the smoother's history:
    the first kept step of a long track still sees earlier recorded steps
    (it differs from the raw score for nonconstant input)."""
    rows = []
    for s in range(130):
        rows.append(dict(tag="a", treatment=1, gap_before=0,
                         dist_to_dest_grad_m=float(s * 60.0 + 60)))
    for s in range(30):
        rows.append(dict(tag="b", treatment=1, gap_before=0,
                         dist_to_dest_grad_m=float(s * 60.0 + 60)))
    df = pd.DataFrame(rows)
    df["treatment"] = df["treatment"].astype("category")
    # smoothable gradient: score = 0.1 + 0.006*s on tag a's steps
    sa = 0.1 + 0.006 * np.arange(130)
    sb = 0.1 + 0.006 * np.arange(30)
    vals = np.concatenate([sa, sb])[None, :].repeat(6, axis=0)
    evi = np.clip(vals, 0, 1)
    _, out10 = ph.tag_curves_kernel_by_treatment(
        df, evi, x_kind="steps_from_end", last_n_steps=25,
        steps_x_units="m", step_length_m=60.0, window=10, hdi_prob=0.90)
    _, out1 = ph.tag_curves_kernel_by_treatment(
        df, evi, x_kind="steps_from_end", last_n_steps=25,
        steps_x_units="m", step_length_m=60.0, window=1, hdi_prob=0.90)
    a10 = out10[1]["tags"]["a"]
    a1 = out1[1]["tags"]["a"]
    assert np.isfinite(a10["mean"]).sum() > 20
    # the smoothed curve lags the raw scores on the increasing segment
    assert not np.allclose(a10["mean"], a1["mean"], equal_nan=True)


# ---------------------------------------------------------------------------
# Python <-> R agreement
# ---------------------------------------------------------------------------

def _extract_r_function(src, name):
    start = src.find(f"{name} <- function")
    if start == -1:
        raise AssertionError(f"R {name} not found in bat_homing/posthoc.R")
    ob = src.find("{", start)
    depth, i = 0, ob
    while True:
        if src[i] == "{":
            depth += 1
        elif src[i] == "}":
            depth -= 1
            if depth == 0:
                break
        i += 1
    return src[start: i + 1]


def _find_rscript():
    import shutil
    for cand in (
        shutil.which("Rscript"),
        "/home/jake/miniforge3/envs/r453/bin/Rscript",
    ):
        if cand and Path(cand).exists():
            return cand
    return None


_R_INTERVALS = _REPO_ROOT / "R" / "intervals.R"
_R_SEGMENTATION = _REPO_ROOT / "R" / "segmentation.R"


def test_python_r_make_curves_agreement(tmp_path):
    """The full curve engines agree on a shared fixture (gaps included)."""
    rscript = _find_rscript()
    if rscript is None:
        pytest.skip("Rscript not available")

    r_src = (_REPO_ROOT / "notebooks_r" / "bat_homing" / "posthoc.R").read_text()
    funcs = "\n".join(_extract_r_function(r_src, name)
                      for name in ("summarize_curve", "make_curves"))
    (tmp_path / "r_funcs.R").write_text(_R_INTERVALS.read_text() + "\n" + _R_SEGMENTATION.read_text() + "\n" + funcs + "\n")

    rng = np.random.default_rng(9)
    rows = []
    for tag, treat, n in [("1", 1, 60), ("2", 1, 45), ("3", 2, 50), ("4", 2, 30)]:
        for s in range(n):
            rows.append({
                "tag": tag,
                "treatment": treat,
                "gap_before": 1 if s in (12, 33) else 0,
                "dist_to_dest_grad_m": float(60 * (n - s) + rng.normal(0, 15)),
            })
    df = pd.DataFrame(rows)
    draws = rng.uniform(0.0, 1.0, (200, len(df)))
    df["treatment"] = df["treatment"].astype("category")

    df.to_csv(tmp_path / "df.csv", index=False)
    np.savetxt(tmp_path / "draws.txt", draws.T)  # R orientation: steps x draws

    runner = tmp_path / "run.R"
    runner.write_text(
        "args <- commandArgs(trailingOnly = TRUE)\n"
        f"quick_run <- FALSE\n"
        "df_track <- read.csv(args[1])\n"
        "df_track$tag <- factor(df_track$tag)\n"
        "df_track$treatment <- factor(df_track$treatment)\n"
        "draws <- as.matrix(read.table(args[2]))\n"
        "source(args[3])\n"
        "curves <- make_curves('distance', draws, hdi_prob = 0.90, "
        "window = 10L, min_tags_at_x = 1L)\n"
        "p <- curves$population[order(curves$population$treatment, "
        "curves$population$x), ]\n"
        "write.table(data.frame(x = p$x, mean = p$mean, low = p$low, "
        "high = p$high, treatment = as.integer(p$treatment)), args[4], "
        "row.names = FALSE, col.names = FALSE, quote = FALSE, sep = ',')\n"
    )
    proc = subprocess.run(
        [rscript, str(runner), str(tmp_path / "df.csv"),
         str(tmp_path / "draws.txt"), str(tmp_path / "r_funcs.R"),
         str(tmp_path / "r_pop.csv")],
        cwd=str(tmp_path), capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr

    r_pop = pd.read_csv(tmp_path / "r_pop.csv", header=None,
                        names=["x", "mean", "low", "high", "treatment"])
    levels, out = ph.population_curve_kernel_per_tag(
        df, draws, x_kind="distance", dist_col="dist_to_dest_grad_m",
        window=10, hdi_prob=0.90, min_tags_at_x=1)
    frames = []
    for t in levels:
        b = out[t]
        fin = np.isfinite(b["mean"])
        frames.append(pd.DataFrame({
            "x": b["x_mid"][fin], "mean": b["mean"][fin],
            "low": b["lo"][fin], "high": b["hi"][fin],
            "treatment": int(t)}))
    py_pop = pd.concat(frames).sort_values(["treatment", "x"]).reset_index(drop=True)
    r_pop = r_pop.sort_values(["treatment", "x"]).reset_index(drop=True)
    assert len(r_pop) == len(py_pop) and len(py_pop) > 10
    for col in ("x", "mean", "low", "high"):
        assert np.allclose(r_pop[col].to_numpy(float),
                           py_pop[col].to_numpy(float), atol=1e-8), col
