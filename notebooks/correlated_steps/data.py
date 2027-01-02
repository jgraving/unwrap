"""The step tables of the five studies, in one layout for the correlated-steps analysis.

Each study's own package builds its modelling table (the rows its pinned
fits were sampled on); this module adds where each row sits along its
animal's path, so that the analysis can pair steps that are ``k`` apart and
keep every ``k``-th step:

* ``animal``: the unit of the permutation null and the bootstrap (a locust,
  a bat tag, a zebra or a beetle);
* ``run``: an uninterrupted stretch of steps (a locust's whole track, a
  bat's tracking segment, a zebra's steps between tracking breaks on one
  side of the approach, a beetle's trials under one light condition);
* ``pos``: the step's position along its run, counted so that consecutive
  steps differ by one even where the study dropped a row (a bat step
  without a usable bearing, a beetle trial without a heading).

Two steps are ``k`` apart when they share ``run`` and their ``pos`` differ
by ``k``. :func:`thin` keeps every ``k``-th step of every run, which keeps
the step length (and so the meaning of each heading and predictor) and
only halves (or thirds) the number of steps.

:data:`STUDIES` lists each study with its spacing and unit. The tables are
built from the data each study pins in ``jgraving/unwrap-data``; nothing
here changes a row or a predictor, so the full table of every study is
exactly the table its pinned fit was sampled on.
"""
from __future__ import annotations

import contextlib
import io
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from unwrap.autocorrelation import Steps


@dataclass(frozen=True)
class Study:
    key: str
    title: str
    #: distance between successive steps, in ``unit``
    spacing: float
    unit: str
    #: the column holding each step's heading (radians)
    heading: str


STUDIES = {
    "locust_marching": Study("locust_marching", "Locust density–order", 9.0,
                              "body lengths", "y"),
    "locust_decision": Study("locust_decision", "Locust mixture", 9.0,
                             "body lengths", "direction"),
    "bat_homing": Study("bat_homing", "Bats", 20.0, "m", "HeadingRadians"),
    "zebra_group_escape": Study("zebra_group_escape", "Zebras",
                                5.0, "m", "Heading"),
    "beetle_light_pollution": Study("beetle_light_pollution", "Beetles", 1.0,
                                    "trials", "HeadingRadians"),
}

#: Bat preprocessing (the notebook's cells 7, 9 and 12; ``bat_homing.ipynb``).
BAT_METRIC_EPSG = 32636
BAT_ROOST = (33.112373, 35.584135)


def with_runs(df, animal, run, pos):
    out = df.copy()
    out["animal"] = np.asarray(animal)
    out["run"] = pd.factorize(pd.Series(list(zip(out["animal"], np.asarray(run)))))[0]
    out["pos"] = np.asarray(pos, dtype=np.int64)
    out.attrs = dict(df.attrs)
    return out


def locust_length(step_length):
    """A step length in body lengths, in the trajectories' units (``None``
    keeps the study's own step length)."""
    from locust_marching.data import BODY_LENGTH

    return None if step_length is None else float(step_length) * BODY_LENGTH


def locust_marching_steps(data_root=None, step_length=None):
    """The density--order steps (``locust_marching.fit.load_steps``), at
    ``step_length`` body lengths when given. Each locust is one
    rediscretized track, so the run is the animal and the position is the
    row's order within it."""
    from locust_marching import fit as la_fit

    with contextlib.redirect_stdout(io.StringIO()):  # it prints the number of steps
        df = la_fit.load_steps(data_root=data_root, step_length=locust_length(step_length))
    animal = df["animal_id"].to_numpy()
    return with_runs(df, animal, np.zeros(len(df), int),
                     df.groupby("animal_id", sort=False).cumcount())


def locust_decision_steps(data_root=None, step_length=None):
    """The direction-choice steps (``locust_decision.fit.load_steps``), one
    track per locust, at ``step_length`` body lengths when given."""
    from locust_decision import fit as ld_fit

    # ``locust_decision.fit.load_steps`` takes the directory holding the
    # checkout (the ``UNWRAP_DATA_ROOT`` layout), the other loaders the checkout
    df = ld_fit.load_steps(data_root=None if data_root is None else Path(data_root).parent,
                           step_length=locust_length(step_length))
    animal = df["animal_id"].to_numpy()
    return with_runs(df, animal, np.zeros(len(df), int),
                     df.groupby("animal_id", sort=False).cumcount())


def bat_steps(data_root=None, step_length=None):
    """The bat modelling table (``bat_homing.data.build_modeling_table``)
    with each row's tracking segment and its position in the resampled
    track, at ``step_length`` m (20 m by default). The table drops rows
    without a usable bearing (the first point of each segment), so positions come from the resampled rows, not the
    kept ones."""
    import contextlib
    import io

    from unwrap.datasets import (bat_homing_lake_outline_path,
                                 load_bat_homing_info, load_bat_homing_tracks)

    from bat_homing import data as bat_data

    quiet = io.StringIO()
    with contextlib.redirect_stdout(quiet):
        meta = load_bat_homing_info(data_root=data_root)
        raw = load_bat_homing_tracks(data_root=data_root)
        steps = bat_data.homing_steps(raw, **({} if step_length is None
                                           else {"step_length": float(step_length)}))
        steps["resampled_row"] = np.arange(len(steps))
        merged = bat_data.merge_tag_metadata(steps, meta)
        merged = bat_data.add_dist_and_angle_to_destination(
            merged,
            LAKE_GEOJSON=bat_homing_lake_outline_path(data_root=data_root),
            METRIC_EPSG=BAT_METRIC_EPSG, ROOST_LAT=BAT_ROOST[0], ROOST_LON=BAT_ROOST[1],
            lake_grid_res_m=20.0, lake_domain_margin_m=None,
            lake_field="harmonic")
        df = bat_data.build_modeling_table(merged.copy())
    df = df.reset_index(drop=True)
    animal = df["tag"].astype(str).to_numpy()
    return with_runs(df, animal, df["segment_id"].to_numpy(),
                     df["resampled_row"].to_numpy())


def zebra_steps(data_root=None, step_length=None, *, every_step=False):
    """The steps that the full zebra model is fitted to: those that directly follow
    another step (``zebra_group_escape.data.with_previous_heading``), at the study's 5 m unless
    ``step_length`` (m) is given. ``every_step`` also includes the first step of each
    uninterrupted sequence, which has no previous heading. Gaps in the tracking and the
    start of the approach begin a new run."""
    from pathlib import Path

    from zebra_group_escape import data as zebra_data

    kw = {} if step_length is None else {"step_length": float(step_length)}
    df = zebra_data.build_step_table(
        data_root=None if data_root is None else Path(data_root), **kw)
    df = (df if every_step else zebra_data.with_previous_heading(df)).reset_index(drop=True)
    # not in the model, but in the tables that the fits are checked against
    df["FocalSpeedSquared"] = zebra_data.standardize(df["FocalSpeed"] ** 2)
    individual = df["Individual"].astype(str).to_numpy()
    new_run = np.ones(len(df), bool)
    new_run[1:] = (individual[1:] != individual[:-1]) | (
        df["FrameStart"].to_numpy()[1:] != df["FrameEnd"].to_numpy()[:-1])
    run = np.cumsum(new_run)
    pos = pd.Series(np.ones(len(df), int)).groupby(run).cumsum().to_numpy() - 1
    return with_runs(df, individual, run, pos)


def beetle_steps(data_root=None):
    """The beetle trials (``beetle_light_pollution.data.load_model_table``).
    A beetle's trials under one light condition form a run, in trial order;
    a trial without a heading leaves a gap. The light changes a beetle's
    direction, so the unit of the null and the centring (``animal``) is a
    beetle under one condition."""
    from beetle_light_pollution import data as beetle_data

    df = beetle_data.load_model_table(data_root=data_root)
    df = df.reset_index(drop=True)
    animal = (df["Individual"].astype(str) + "|" + df["Light"].astype(str)).to_numpy()
    trial = pd.to_numeric(df["Trial"]).to_numpy().astype(int)
    return with_runs(df, animal, df["Light"].to_numpy(), trial)


LOADERS = {
    "locust_marching": locust_marching_steps,
    "locust_decision": locust_decision_steps,
    "bat_homing": bat_steps,
    "zebra_group_escape": zebra_steps,
    "beetle_light_pollution": beetle_steps,
}


def load_steps(key, data_root=None, step_length=None):
    """The step table of study ``key`` (see :data:`STUDIES`), rediscretized
    at ``step_length`` (in the study's unit) by the study's own code when
    given; the beetle trials have no step length."""
    if step_length is None:
        return LOADERS[key](data_root=data_root)
    if key == "beetle_light_pollution":
        raise ValueError("the beetle trials have no step length")
    return LOADERS[key](data_root=data_root, step_length=step_length)


def trajectories(key, step_length, data_root=None):
    """The recorded track of each animal of a trajectory study, as
    :func:`unwrap.autocorrelation.step_length_correlation` takes it, and
    ``step_length`` (in the study's unit) in the unit of the positions. The
    tracks are cut where the study cuts them before it takes steps: at the gaps
    of the bats, which depend on the step length, and at the tracking glitches
    and the approach of the zebras."""
    if key in ("locust_marching", "locust_decision"):
        from unwrap.datasets import load_locust_decision, load_locust_marching

        load = load_locust_marching if key == "locust_marching" else load_locust_decision
        raw = load(data_root=data_root)[["X", "Y", "fname"]].dropna()
        return ([[g[["X", "Y"]].to_numpy(float)] for _, g in raw.groupby("fname", sort=False)],
                locust_length(step_length))
    if key == "bat_homing":
        import pyproj
        from unwrap.datasets import load_bat_homing_tracks

        from bat_homing.data import MAX_GAP_DAYS, MAX_GAP_STEPS

        raw = load_bat_homing_tracks(data_root=data_root).dropna(subset=["lat", "lon", "time"])
        project = pyproj.Transformer.from_crs(4326, BAT_METRIC_EPSG, always_xy=True).transform
        out = []
        for _, g in raw.groupby("tag", sort=False):
            g = g.sort_values("time", kind="stable")
            xy = np.column_stack(project(g["lon"].to_numpy(), g["lat"].to_numpy()))
            gap = ((np.hypot(*np.diff(xy, axis=0).T) > MAX_GAP_STEPS * step_length)
                   | (np.diff(g["time"].to_numpy(float)) > MAX_GAP_DAYS))
            out.append(np.split(xy, np.flatnonzero(gap) + 1))
        return out, float(step_length)
    if key == "zebra_group_escape":
        from zebra_group_escape import data as zebra_data

        out = []
        for flight in zebra_data.FLIGHTS:
            _, positions, _, segments, approach = zebra_data.flight_arrays(
                flight, None if data_root is None else Path(data_root))
            for xy, segment in zip(positions, segments):
                seen = np.isfinite(xy).all(1)
                piece = (2 * segment + approach)[seen]
                out.append([xy[seen][piece == p] for p in np.unique(piece)])
        return out, float(step_length)
    raise KeyError(key)


def thin(df, every, offset=0):
    """Every ``every``-th step of each run, starting at position ``offset``
    (``offset=1`` with ``every=2`` is the other half). Row order and every
    column, including each study's standardized predictors, are unchanged."""
    keep = (df["pos"].to_numpy() % every) == offset
    out = df.loc[keep].reset_index(drop=True)
    out.attrs = dict(df.attrs)
    return out


def steps(df):
    """The order of the steps of a study's table (:class:`unwrap.autocorrelation.Steps`)."""
    return Steps(df["animal"], df["run"], df["pos"])
