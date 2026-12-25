"""Runs of supported steps and smoothed scores (``unwrap.segmentation``), and their
agreement with ``R/segmentation.R``."""
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unwrap.segmentation import find_segments, first_segment, smooth_scores, summarize_first_segment

ROOT = Path(__file__).resolve().parents[1]
RSCRIPT = shutil.which("Rscript")

#: 0 to 2 supported, 3 not, 4 to 7 supported, 8 and 9 not, 10 to 15 supported
SUPPORT = np.array([1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1]) * 0.9


# ---------------------------------------------------------------------------
# find_segments
# ---------------------------------------------------------------------------

def _runs(segments):
    return list(zip(segments["start"], segments["end"], segments["length"], segments["at_start"]))


def test_segments_need_the_minimum_length():
    assert _runs(find_segments(SUPPORT, min_length=3)) == [
        (0, 2, 3, True), (4, 7, 4, False), (10, 15, 6, False)]
    assert _runs(find_segments(SUPPORT, min_length=5)) == [(10, 15, 6, False)]
    assert find_segments(SUPPORT, min_length=7).empty
    assert find_segments([]).empty


def test_the_threshold_is_included():
    assert len(find_segments(np.full(6, 0.5))) == 1
    assert find_segments(np.full(6, 0.5), threshold=0.51).empty
    assert len(find_segments(np.ones(6, bool))) == 1


def test_a_gap_and_missing_support_end_a_segment():
    gap = np.zeros(16, bool)
    gap[3] = True
    assert _runs(find_segments(np.ones(16), gap_before=gap, min_length=2)) == [
        (0, 2, 3, True), (3, 15, 13, False)]
    support = np.ones(16)
    support[3] = np.nan
    assert _runs(find_segments(support, min_length=2)) == [
        (0, 2, 3, True), (4, 15, 12, False)]


def test_a_bout_stays_in_its_group():
    group = np.repeat(["b", "a"], [4, 12])
    segments = find_segments(np.ones(16), group=group, min_length=3)
    assert list(segments["group"]) == ["b", "a"]
    assert _runs(segments) == [(0, 3, 4, True), (4, 15, 12, True)]
    # rows of two groups in turn
    segments = find_segments(np.ones(8), group=np.tile([1, 2], 4), min_length=4)
    assert _runs(segments) == [(0, 6, 4, True), (1, 7, 4, True)]


def test_averages_over_a_bout_ignore_missing_values():
    y = np.where(np.arange(16) < 13, 0.1, np.pi)
    y[10] = np.nan
    toward = np.where(np.isnan(y), np.nan, np.abs(y) < np.pi / 4)
    segments = find_segments(SUPPORT, min_length=5, average={"toward": toward})
    assert segments.loc[0, "toward"] == pytest.approx(2 / 5)
    assert segments.loc[0, "mean_support"] == pytest.approx(0.9)


@pytest.mark.parametrize("bad", [
    {"min_length": 0}, {"min_length": 2.5}, {"group": np.zeros(3)}, {"gap_before": np.zeros(3)},
    {"group": np.full(16, np.nan)}, {"gap_before": np.full(16, np.nan)},
    {"average": {"length": np.zeros(16)}}, {"average": {"toward": np.zeros(3)}}])
def test_find_segments_rejects(bad):
    with pytest.raises(ValueError):
        find_segments(SUPPORT, **bad)


# ---------------------------------------------------------------------------
# first_segment
# ---------------------------------------------------------------------------

def test_first_segment_is_the_first_row_of_find_segments():
    supported = np.random.default_rng(4).random((60, 200)) < 0.6
    starts = first_segment(supported, min_length=5)
    expected = []
    for draw in supported.T:
        segments = find_segments(draw, min_length=5)
        expected.append(segments["start"].iloc[0] if len(segments) else -1)
    np.testing.assert_array_equal(starts, expected)
    assert (starts == -1).any() and (starts >= 0).any()


def test_summarize_first_segment():
    found = summarize_first_segment(np.array([4] * 5 + [6] * 85 + [9] * 5 + [-1] * 5))
    assert found == {"probability": 0.95, "median": 6, "lo": 6, "hi": 9} or \
        found == {"probability": 0.95, "median": 6, "lo": 4, "hi": 6}
    assert summarize_first_segment(np.full(5, -1))["median"] is None
    assert summarize_first_segment(np.array([-1, 3]))["hi"] == 3


def test_first_segment_rejects_scores():
    with pytest.raises(ValueError, match="True or False"):
        first_segment(np.full((5, 2), 0.7))
    with pytest.raises(ValueError, match="shape"):
        first_segment(np.ones(5, bool))


# ---------------------------------------------------------------------------
# smooth_scores
# ---------------------------------------------------------------------------

def _alpha(window):
    return 2.0 / (1.0 + np.sqrt(window))


# ---------------------------------------------------------------------------
# smooth_scores: identity, constants, ranges, validation
# ---------------------------------------------------------------------------

def test_w1_is_exact_identity():
    rng = np.random.default_rng(0)
    q = rng.uniform(0.0, 1.0, (40, 7))
    valid = np.ones(40, dtype=bool)
    gap = rng.random(40) < 0.2
    out = smooth_scores(q, valid, gap, 1)
    assert out is not q          # a copy, never the input object
    assert np.array_equal(out, q)  # exactly, bit for bit
    # NaN rows survive untouched at W=1
    qn = q.copy()
    qn[[3, 11]] = np.nan
    validn = np.ones(40, dtype=bool)
    validn[[3, 11]] = False
    outn = smooth_scores(qn, validn, np.zeros(40, dtype=bool), 1)
    assert np.array_equal(outn, qn, equal_nan=True)


def test_constants_remain_constant():
    rng = np.random.default_rng(1)
    for window in (1, 2, 5, 10, 20, 30):
        q = np.full((25, 4), 0.37)
        out = smooth_scores(q, np.ones(25, dtype=bool),
                                     np.zeros(25, dtype=bool), window)
        assert np.allclose(out, 0.37)
    # constants with gaps/missing too (rows keep raw/NaN, rest stay constant)
    q = np.full((25, 4), 0.37)
    valid = np.ones(25, dtype=bool)
    valid[7] = False
    q[7] = np.nan
    gap = np.zeros(25, dtype=bool)
    gap[15] = True
    out = smooth_scores(q, valid, gap, window)
    ok = valid.copy()
    ok[15] = False
    assert np.allclose(out[ok], 0.37)
    assert np.all(np.isnan(out[7]))
    assert np.allclose(out[15], 0.37)


def test_outputs_stay_in_unit_interval():
    rng = np.random.default_rng(2)
    q = rng.uniform(0.0, 1.0, (50, 9))
    out = smooth_scores(q, np.ones(50, dtype=bool),
                        np.zeros(50, dtype=bool), 10)
    assert np.nanmin(out) >= 0.0 and np.nanmax(out) <= 1.0


@pytest.mark.parametrize("window", [True, False, 0, 2.5, -1, "10", None,
                                    np.bool_(True), np.float64(10.0)])
def test_window_validation(window):
    q = np.full((4, 2), 0.5)
    with pytest.raises(ValueError):
        smooth_scores(q, np.ones(4, dtype=bool),
                        np.zeros(4, dtype=bool), window)


def test_shape_and_value_validation():
    q = np.full((4, 2), 0.5)
    with pytest.raises(ValueError):
        smooth_scores(q[None], np.ones(1, dtype=bool), None, 5)
    with pytest.raises(ValueError):  # mask length mismatch
        smooth_scores(q, np.ones(3, dtype=bool),
                        np.zeros(4, dtype=bool), 5)
    bad = q.copy()
    bad[2, 0] = np.nan            # NaN on a VALID row
    with pytest.raises(ValueError):
        smooth_scores(bad, np.ones(4, dtype=bool),
                        np.zeros(4, dtype=bool), 5)
    with pytest.raises(ValueError, match="missing"):
        smooth_scores(q, None, np.array([0, np.nan, 0, 0]), 5)


def test_one_draw_and_the_defaults():
    q = np.random.default_rng(3).normal(size=(20, 1))
    q[6] = np.nan
    ok = np.isfinite(q[:, 0])
    np.testing.assert_array_equal(smooth_scores(q[:, 0], window=5),
                                  smooth_scores(q, ok, np.zeros(20, bool), 5)[:, 0])


# ---------------------------------------------------------------------------
# Exact algorithm: normalized weights, partial windows, truncation
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("window", [2, 3, 5, 10, 20, 30])
def test_analytic_weights_short_sequence(window):
    """scores=[1,0,0,0,0]: out[i] equals the analytic normalized weights."""
    q = np.zeros((5, 1))
    q[0, 0] = 1.0
    out = smooth_scores(q, np.ones(5, dtype=bool),
                        np.zeros(5, dtype=bool), window)
    d = 1.0 - _alpha(window)
    # out[i] = weight of step 0 within a trailing window ending at i:
    # decay**i / sum(decay**k for k in 0..min(i, window-1)) once step 0 is
    # still inside the window, and 0 once the W-step truncation drops it.
    for i in range(5):
        if i >= window:
            assert np.isclose(out[i, 0], 0.0), f"W={window} step {i} truncated"
            continue
        m = i + 1
        expected = d ** i / sum(d ** k for k in range(m))
        assert np.isclose(out[i, 0], expected, rtol=0, atol=1e-12), \
            f"W={window} step {i}"


def test_weights_match_issue_example_w10():
    # Issue: at W=10 the current and preceding steps get ~48%, 25%, 13%, 7%
    d = 1.0 - _alpha(10)
    w = np.array([d ** k for k in range(10)])[::-1]
    w = w / w.sum()
    assert np.isclose(w[-1], 0.48, atol=0.01)
    assert np.isclose(w[-2], 0.25, atol=0.01)
    assert np.isclose(w[-3], 0.13, atol=0.01)
    assert np.isclose(w[-4], 0.07, atol=0.01)


def test_window_truncation_at_W():
    """With W=3 the step at index 5 must not see steps 0 or 1."""
    q = np.zeros((6, 1))
    q[0, 0] = 1.0
    out = smooth_scores(q, np.ones(6, dtype=bool),
                        np.zeros(6, dtype=bool), 3)
    assert out[5, 0] == 0.0
    q[3, 0] = 1.0  # first index inside the W=3 window ending at 5
    out2 = smooth_scores(q, np.ones(6, dtype=bool),
                                  np.zeros(6, dtype=bool), 3)
    assert out2[5, 0] > 0.0


def test_short_tracks_partial_windows():
    """Tracks shorter than W normalize over the available steps."""
    q = np.array([[0.2], [0.8]])
    out = smooth_scores(q, np.ones(2, dtype=bool),
                        np.zeros(2, dtype=bool), 10)
    d = 1.0 - _alpha(10)
    assert np.isclose(out[0, 0], 0.2)
    assert np.isclose(out[1, 0], (0.8 + d * 0.2) / (1.0 + d))


# ---------------------------------------------------------------------------
# Chronology, gaps and missing rows
# ---------------------------------------------------------------------------

def test_future_observations_cannot_affect_the_past():
    rng = np.random.default_rng(3)
    q = rng.uniform(0.0, 1.0, (30, 5))
    valid = np.ones(30, dtype=bool)
    gap = np.zeros(30, dtype=bool)
    base = smooth_scores(q, valid, gap, 7)
    q2 = q.copy()
    q2[15:] = rng.uniform(0.0, 1.0, (15, 5))
    out2 = smooth_scores(q2, valid, gap, 7)
    assert np.allclose(out2[:15], base[:15])


def test_gap_crossing_rows_and_segment_isolation():
    rng = np.random.default_rng(4)
    n = 20
    q = rng.uniform(0.0, 1.0, (n, 5))
    valid = np.ones(n, dtype=bool)
    gap = np.zeros(n, dtype=bool)
    gap[10] = True
    out = smooth_scores(q, valid, gap, 6)
    # the gap-crossing heading retains its RAW score ...
    assert np.array_equal(out[10], q[10])
    # ... the step right after it starts fresh ...
    assert np.array_equal(out[11], q[11])
    # ... and history never crosses the gap: changing the pre-gap segment
    # cannot move any post-gap result.
    q2 = q.copy()
    q2[:10] = rng.uniform(0.0, 1.0, (10, 5))
    out2 = smooth_scores(q2, valid, gap, 6)
    assert np.allclose(out2[10:], out[10:])
    assert not np.allclose(out2[:10], out[:10])  # pre-gap itself did change


def test_missing_rows_reset_history_and_keep_missing_values():
    rng = np.random.default_rng(5)
    n = 12
    q = rng.uniform(0.0, 1.0, (n, 4))
    valid = np.ones(n, dtype=bool)
    valid[4] = False
    q[4] = np.nan          # missing rows arrive as NaN
    out = smooth_scores(q, valid, np.zeros(n, dtype=bool), 5)
    assert np.all(np.isnan(out[4]))       # missing values retained
    assert np.array_equal(out[5], q[5])   # next valid step starts fresh
    # and history cannot cross the missing row backwards either
    q2 = q.copy()
    q2[:4] = rng.uniform(0.0, 1.0, (4, 4))
    out2 = smooth_scores(q2, valid, np.zeros(n, dtype=bool), 5)
    assert np.allclose(out2[5:], out[5:])


def test_away_facing_valid_steps_contribute():
    """Low (away-facing) valid scores pull the trailing mean down like any
    other valid score."""
    q = np.vstack([np.full((6, 1), 0.9), np.full((6, 1), 0.1),
                   np.full((6, 1), 0.9)])
    out = smooth_scores(q, np.ones(18, dtype=bool),
                        np.zeros(18, dtype=bool), 10)
    # during the away stretch the recency-weighted value drops below 0.9 ...
    assert out[9, 0] < 0.8
    # ... and recovers while staying between the levels (never overshoots)
    assert 0.1 < out[13, 0] < 0.9


def test_anti_correlated_draws_filter_before_summarizing():
    """Per-draw filtering must precede intervals.

    Two perfectly anti-correlated joint draws q and 1-q have a constant
    pointwise MEAN of 0.5. Smoothing each draw first (linearity) keeps the
    mean at 0.5 but preserves the per-draw spread, so intervals computed
    AFTER filtering stay wide -- whereas summarizing/intervaling the raw
    means first would collapse them.
    """
    n = 12
    t = np.linspace(0.0, 1.0, n)[:, None]
    q = np.hstack([t, 1.0 - t])
    out = smooth_scores(q, np.ones(n, dtype=bool),
                        np.zeros(n, dtype=bool), 4)
    mid = slice(4, 8)
    assert np.allclose(out[mid].mean(axis=1), 0.5)   # mean survives
    spread = np.abs(out[mid, 0] - out[mid, 1])       # intervals survive
    assert spread.max() > 0.25
    assert spread.min() > 0.0


# ---------------------------------------------------------------------------
# Step-change: jump, distortion and lag versus raw and boxcar
# ---------------------------------------------------------------------------

def _boxcar_trailing(scores, window):
    """Equal-weight trailing mean with partial windows (the reference the
    issue asks the recency filter to beat on distortion/lag)."""
    q = np.asarray(scores, float)
    out = q.copy()
    for i in range(1, len(q)):
        lo = max(0, i - window + 1)
        out[i] = q[lo:i + 1].mean(axis=0)
    return out


@pytest.mark.parametrize("window", [2, 5, 10, 20, 30])
def test_step_change_jumps_distortion_and_lag(window):
    n = 120
    edge = 60
    truth = np.where(np.arange(n) < edge, 0.2, 0.8)[:, None]
    raw_jump = float(np.abs(np.diff(truth[:, 0])).max())

    rec = smooth_scores(truth, np.ones(n, dtype=bool),
                        np.zeros(n, dtype=bool), window)
    box = _boxcar_trailing(truth, window)

    # (1) adjacent jumps shrink versus raw
    jump_rec = float(np.abs(np.diff(rec[:, 0])).max())
    assert jump_rec < raw_jump

    # (2) less distortion than the equal-weight trailing mean at the same W
    dev_rec = float(np.abs(rec[:, 0] - truth[:, 0]).mean())
    dev_box = float(np.abs(box[:, 0] - truth[:, 0]).mean())
    assert dev_rec < dev_box

    # (3) less lag: the recency filter crosses the midpoint of the step
    # strictly earlier than the boxcar (strict > so the boxcar's exact
    # half-value on the jump step does not count as a crossing).
    def crossing(x):
        idx = np.flatnonzero(x > 0.5)
        return idx[0] if idx.size else n
    assert crossing(rec[:, 0]) < crossing(box[:, 0])


# ---------------------------------------------------------------------------
# Python and R agreement
# ---------------------------------------------------------------------------

def _r_fixtures():
    """Shared fixtures: gaps, missing headings, away-facing steps and a
    short track (shorter than W)."""
    rng = np.random.default_rng(42)
    cases = []
    # (scores [steps x draws], valid, gap_before, window)
    q = rng.uniform(0.0, 1.0, (18, 6))
    valid = np.ones(18, dtype=bool)
    valid[5] = False
    q[5] = np.nan                      # missing heading
    gap = np.zeros(18, dtype=bool)
    gap[11] = True                     # gap-crossing heading
    cases.append((q, valid, gap, 10))
    # away-facing stretch + short track + gap at the first step
    s = np.vstack([np.full((4, 3), 0.85), np.full((4, 3), 0.1),
                   np.full((4, 3), 0.85)])
    gap2 = np.zeros(12, dtype=bool)
    gap2[0] = True
    cases.append((s, np.ones(12, dtype=bool), gap2, 20))
    # track much shorter than W (partial window everywhere)
    cases.append((rng.uniform(0.0, 1.0, (3, 4)), np.ones(3, dtype=bool),
                  np.zeros(3, dtype=bool), 10))
    return cases


def _run_r(tmp_path, code):
    source = "".join(f"source('{(ROOT / 'R' / name).as_posix()}')\n"
                     for name in ("intervals.R", "segmentation.R"))
    (tmp_path / "run.R").write_text(source + code)
    result = subprocess.run([RSCRIPT, "run.R"], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
@pytest.mark.parametrize("case", range(3))
def test_r_smooth_scores_agrees(tmp_path, case):
    scores, valid, gap, window = _r_fixtures()[case]
    np.savetxt(tmp_path / "scores.txt", scores, fmt="%.17g")
    np.savetxt(tmp_path / "masks.txt", np.column_stack([valid, gap]).astype(int), fmt="%d")
    _run_r(tmp_path, f"""
scores <- unname(as.matrix(read.table('scores.txt', na.strings = 'nan')))
masks <- read.table('masks.txt') == 1
out <- smooth_scores(scores, masks[, 1], masks[, 2], {window}L)
write.table(format(out, digits = 17), 'out.txt', row.names = FALSE, col.names = FALSE,
            quote = FALSE)
""")
    np.testing.assert_allclose(np.genfromtxt(tmp_path / "out.txt", missing_values="NA"),
                               smooth_scores(scores, valid, gap, window), atol=1e-12)


@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_segments_agree(tmp_path):
    rng = np.random.default_rng(8)
    support = np.repeat(rng.random(60), rng.integers(1, 9, 60))
    support[rng.random(len(support)) < 0.03] = np.nan
    n = len(support)
    table = pd.DataFrame({"support": support, "group": np.sort(rng.integers(0, 4, n)),
                          "gap": (rng.random(n) < 0.03).astype(int),
                          "toward": rng.integers(0, 2, n)})
    table.to_csv(tmp_path / "steps.csv", index=False)
    supported = rng.random((40, 100)) < 0.6
    np.savetxt(tmp_path / "supported.txt", supported.astype(int), fmt="%d")
    _run_r(tmp_path, """
d <- read.csv('steps.csv')
segments <- find_segments(d$support, group = d$group, gap_before = d$gap, min_length = 3,
                    average = list(toward = d$toward))
write.csv(segments, 'segments.csv', row.names = FALSE)
starts <- first_segment(unname(as.matrix(read.table('supported.txt'))) == 1, 5)
writeLines(as.character(starts), 'starts.txt')
write.csv(as.data.frame(summarize_first_segment(starts)), 'summary.csv', row.names = FALSE)
""")
    r_segments = pd.read_csv(tmp_path / "segments.csv")
    r_segments[["start", "end"]] -= 1
    segments = find_segments(support, group=table["group"], gap_before=table["gap"], min_length=3,
                       average={"toward": table["toward"]})
    assert len(segments) > 10
    pd.testing.assert_frame_equal(r_segments, segments, check_dtype=False)
    starts = first_segment(supported, 5)
    r_starts = np.genfromtxt(tmp_path / "starts.txt", missing_values="NA", filling_values=0) - 1
    np.testing.assert_array_equal(np.nan_to_num(r_starts, nan=-1), starts)
    r_summary = pd.read_csv(tmp_path / "summary.csv").iloc[0]
    summary = summarize_first_segment(starts)
    assert r_summary["probability"] == pytest.approx(summary["probability"])
    for name in ("median", "lo", "hi"):
        assert r_summary[name] - 1 == summary[name]
