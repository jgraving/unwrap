"""Load the data of the example studies.

The data are in a separate repository, ``jgraving/unwrap-data`` on GitHub. The first
call of a loader downloads it once, with git, to ``~/.cache/unwrap-data``. Later calls
only read the local files. To keep the copy somewhere else, set the environment
variable ``UNWRAP_DATA_ROOT``. To update it, call ``ensure_clone(update=True)``.

`Datasets <https://circularstats.org/unwrap/datasets/>`_ lists the studies, how to cite
their data and the licenses.
"""

from __future__ import annotations

import functools
import os
import shutil
import subprocess
import warnings
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

__all__ = [
    "load_beetle_light_pollution",
    "load_locust_marching",
    "load_locust_decision",
    "load_zebra_group_escape",
    "load_zebra_group_escape_raw",
    "load_zebra_group_escape_postures",
    "load_zebra_group_escape_mosaic",
    "load_bat_homing_tracks",
    "load_bat_homing_info",
    "load_bat_homing_lake_outline",
    "bat_homing_lake_outline_path",
    "load_black_bear_activity",
    "ensure_clone",
    "default_data_root",
    "UnwrapDataRepo",
]

DEFAULT_REPO = "jgraving/unwrap-data"
DEFAULT_DATA_ROOT = Path(os.path.expanduser("~/.cache/unwrap-data"))

#: Folder of each example in unwrap-data, and its name before the folders were
#: renamed after the examples. The loaders read either, so that older copies and
#: pinned revisions of the data keep working.
_FORMER_FOLDERS = {
    "beetle_light_pollution": "beetle_security_light",
    "zebra_group_escape": "zebra_bearings",
    "bat_homing": "goldshtein_bats",
    "locust_decision": "directional",
    "locust_marching": "density_order",
    "periwinkle_rotation": "periwinkles",
    "bear_activity": "black_bears",
}


#: Number of files of the locust marching data, numbered from 0.
LOCUST_MARCHING_PARTS = 111


@dataclass
class UnwrapDataRepo:
    """A local copy of the ``unwrap-data`` repository.

    Attributes
    ----------
    root : pathlib.Path
        Its folder.
    shallow : bool
        Whether it has the latest commit only.
    directional_dir : pathlib.Path
        Folder of the locust decision data.
    density_order_dir : pathlib.Path
        Folder of the locust marching data.
    """

    root: Path
    shallow: bool = True

    @property
    def directional_dir(self) -> Path:
        """Folder of the locust decision data."""
        return _example_folder(self.root, "locust_decision")

    @property
    def density_order_dir(self) -> Path:
        """Folder of the locust marching data."""
        return _example_folder(self.root, "locust_marching")


def _example_folder(root: Path, example: str) -> Path:
    """Folder of ``example`` in the copy of the data at ``root``: the current name, or
    the former one if only that exists."""
    current, former = root / example, root / _FORMER_FOLDERS[example]
    return former if former.is_dir() and not current.is_dir() else current


def _git_stream(root: Path, *args: str, check: bool = True) -> None:
    """Run a git command inside a local checkout, with stderr inherited so
    ``--progress`` reporting (download percentage, speed) is visible in
    notebooks and terminals instead of being swallowed."""
    subprocess.run(["git", *args], cwd=root, check=check)


def default_data_root() -> Path:
    """The folder that holds the copy of the data by default.

    Returns
    -------
    pathlib.Path
        The folder in the environment variable ``UNWRAP_DATA_ROOT``, or
        ``~/.cache/unwrap-data``.

    Examples
    --------
    >>> from unwrap.datasets import default_data_root
    >>> root = default_data_root()
    """
    root = os.environ.get("UNWRAP_DATA_ROOT")
    return Path(root).expanduser() if root else DEFAULT_DATA_ROOT


def ensure_clone(
    repo: str = DEFAULT_REPO,
    data_root: Path | None = None,
    *,
    shallow: bool = True,
    force: bool = False,
    update: bool = False,
) -> UnwrapDataRepo:
    """Download the data repository if there is no local copy yet.

    The loaders call it. An existing copy is used as it is, without a connection.

    Parameters
    ----------
    repo : str
        The repository on GitHub, as ``owner/name``.
    data_root : str or pathlib.Path, optional
        Folder in which to put the copy. The default is :func:`default_data_root`.
    shallow : bool
        Download the latest commit only, which is faster and smaller.
    force : bool
        Delete an existing copy first.
    update : bool
        Download the latest version. Changes to the files of the copy are lost.

    Returns
    -------
    UnwrapDataRepo
        The local copy.

    Raises
    ------
    RuntimeError
        If the folder exists but is not a git repository.

    Examples
    --------
    >>> from unwrap.datasets import ensure_clone
    >>> ensure_clone(update=True).root  # doctest: +SKIP
    """
    data_root = Path(data_root) if data_root is not None else default_data_root()
    root = data_root / "unwrap-data"

    if force and root.exists():
        shutil.rmtree(root)
    if not root.exists():
        data_root.mkdir(parents=True, exist_ok=True)
        shallow_flags = ["--depth", "1"] if shallow else []
        subprocess.run(
            ["git", "clone", *shallow_flags, "--progress",
             f"https://github.com/{repo}.git", root],
            check=True,
        )
        return UnwrapDataRepo(root=root, shallow=shallow)
    if not (root / ".git").exists():  # a file in a git worktree
        raise RuntimeError(
            f"{root} exists but is not a git checkout. "
            "Pass force=True to wipe and reclone."
        )
    if update:
        if shallow:
            _git_stream(root, "fetch", "--depth", "1", "--progress", "origin", "main")
            _git_stream(root, "checkout", "main")
            _git_stream(root, "reset", "--hard", "origin/main")
        else:
            _git_stream(root, "pull", "--progress", "--ff-only")
    return UnwrapDataRepo(root=root, shallow=shallow)


def _require_dir(p: Path) -> None:
    if not p.is_dir():
        raise FileNotFoundError(
            f"expected {p} to exist. Run ensure_clone() first, or pass "
            "data_root= to a directory containing the dataset subdirectory."
        )


def _resolve_dir(example: str, data_root: Path | None) -> Path:
    """Folder with the data of ``example``. ``data_root`` may be None (the downloaded
    copy), a copy of unwrap-data, or the folder of the example itself."""
    if data_root is None:
        d = _example_folder(ensure_clone().root, example)
    else:
        root = Path(data_root)
        d = _example_folder(root, example)
        if not d.is_dir():
            d = root
    _require_dir(d)
    return d


def load_locust_decision(
    data_root: Path | None = None,
    *,
    subset: list[str] | None = None,
) -> pd.DataFrame:
    """Load the trajectories of locusts between two groups of virtual locusts.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``locust_decision``. The default is the
        downloaded copy.
    subset : list of str, optional
        Load only the locusts with these values of ``fname``.

    Returns
    -------
    pandas.DataFrame
        One row per tracked position:

        - ``X``, ``Y``: the position in meters;
        - ``fname``: the recording, as its date and time. Each has one locust;
        - ``source_table``: the original file. Its name has the distance of the virtual
          groups, 8 or 50 cm;
        - ``animal_id``: number of the locust, from 0.

    Raises
    ------
    LookupError
        If no locust matches ``subset``.

    Examples
    --------
    >>> from unwrap.datasets import load_locust_decision
    >>> positions = load_locust_decision()  # doctest: +SKIP
    """
    base = _resolve_dir("locust_decision", data_root)
    files = sorted(base.glob("*.parquet"))
    if subset is not None:
        # fname is a trailing "YYYYMMDD_HHMM"; the filename is
        # "<prefix><fname>.parquet". Match on the tail to avoid reading
        # each (one-animal) file just to peek at ``fname``.
        import re

        keep = set(subset)
        tail = re.compile(r"(\d{8}_\d{4})")
        files = [f for f in files if tail.search(f.name).group(1) in keep]
        if not files:
            raise LookupError(f"no directional files matched subset={subset!r}")
    frames = []
    for f in files:
        part = pd.read_parquet(f)
        # Recover which original source table this animal came from
        # (XY_raw_50cm_.h5 vs XY_raw_8cm_.h5) from the filename prefix,
        # so downstream results stay comparable to the original nb.
        part["source_table"] = (
            "XY_raw_50cm_" if f.name.startswith("XY_raw_50cm_") else "XY_raw_8cm_"
        )
        frames.append(part)
    df = pd.concat(frames, ignore_index=True)
    df["animal_id"] = pd.factorize(df["fname"], sort=False)[0].astype("int32")
    return df


def load_locust_marching(
    data_root: Path | None = None,
    *,
    columns_only: list[str] | None = None,
) -> pd.DataFrame:
    """Load the trajectories of locusts among moving virtual locusts.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``locust_marching``. The default is the
        downloaded copy.
    columns_only : list of str, optional
        Read only these columns, to save memory.

    Returns
    -------
    pandas.DataFrame
        One row per tracked position:

        - ``X``, ``Y``: the position in meters;
        - ``fname``: the recording, as its date and time. Each has one locust;
        - ``loss``: share of the frames of the recording that were dropped;
        - ``order``, ``density``: order (how closely their directions agree) and density
          of the virtual locusts;
        - ``groups``: the two together, such as ``0.4_16``.

    Raises
    ------
    RuntimeError
        If a file is missing or cannot be read. Copies made before 2026-12-24 lack four
        files. Update them with ``ensure_clone(update=True)``.

    Examples
    --------
    >>> from unwrap.datasets import load_locust_marching
    >>> positions = load_locust_marching()  # doctest: +SKIP
    """
    base = _resolve_dir("locust_marching", data_root)
    files = sorted(base.glob("*.parquet"))
    if not files:
        raise RuntimeError(f"no parquet parts under {base}")
    names = {f.name for f in files}
    missing = [name for name in (f"XY_part_{i:05d}.parquet" for i in range(LOCUST_MARCHING_PARTS))
               if name not in names]
    if missing:
        raise RuntimeError(
            f"{len(missing)} of {LOCUST_MARCHING_PARTS} locust marching files are missing under "
            f"{base} ({', '.join(missing[:4])}{', ...' if len(missing) > 4 else ''}). The checkout "
            "is probably out of date: update it with git pull, or with "
            "unwrap.datasets.ensure_clone(update=True) for the default one.")
    import pyarrow.parquet as pq

    bad = []
    for f in files:
        try:
            pq.ParquetFile(f)
        except Exception as e:  # noqa: BLE001
            bad.append((f.name, str(e)))
    if bad:
        raise RuntimeError("unreadable locust marching files: "
                           + "; ".join(f"{name}: {why}" for name, why in bad))
    df = pd.concat(
        [pd.read_parquet(f, columns=columns_only) for f in files],
        ignore_index=True,
    )
    return df


def _resolve_file(example: str, filename: str, data_root: Path | None) -> Path:
    """Resolve a single dataset file. ``data_root`` may be None (cloned
    repo), a repo root, or the dataset directory itself."""
    base = _resolve_dir(example, data_root)
    f = (base / filename).expanduser()
    if not f.is_file():
        raise FileNotFoundError(f"expected {f} to exist.")
    return f


def load_beetle_light_pollution(
    data_root: Path | None = None,
    *,
    sep: str = "\t",
) -> pd.DataFrame:
    """Load the headings of dung beetles under a security light.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``beetle_light_pollution``. The default is
        the downloaded copy.
    sep : str
        Separator of the columns in the file.

    Returns
    -------
    pandas.DataFrame
        One row per trial: ``Experiment``, ``Beetle``, ``Trial`` and ``Heading``, in
        degrees.

    Examples
    --------
    >>> from unwrap.datasets import load_beetle_light_pollution
    >>> trials = load_beetle_light_pollution()  # doctest: +SKIP
    """
    f = _resolve_file(
        "beetle_light_pollution", "SecurityLightBergsig.txt", data_root
    )
    return pd.read_csv(f, sep=sep)


#: Rows of ``zebra_bearings_blocks.parquet`` before its conditions were
#: corrected in December 2026.
_MISLABELLED_ZEBRA_BLOCKS = 5417


def load_zebra_group_escape(
    data_root: Path | None = None,
    *,
    columns_only: list[str] | None = None,
) -> pd.DataFrame:
    """Load the headings of zebras before and after an approach.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``zebra_group_escape``. The default is the
        downloaded copy.
    columns_only : list of str, optional
        Read only these columns.

    Returns
    -------
    pandas.DataFrame
        One row per window of 300 video frames of a zebra: ``Track``, ``Observation``,
        ``Condition`` (``pre-approach`` or ``post-approach``), ``PostStimulus`` (the same
        as 0 or 1) and ``HeadingRadians``.

    Warns
    -----
    UserWarning
        If the copy of the data is from before December 2026, when some conditions were
        wrong. Update it with ``ensure_clone(update=True)``.

    See Also
    --------
    load_zebra_group_escape_raw : The headings of every video frame.

    Examples
    --------
    >>> from unwrap.datasets import load_zebra_group_escape
    >>> windows = load_zebra_group_escape()  # doctest: +SKIP
    """
    f = _resolve_file("zebra_group_escape", "zebra_bearings_blocks.parquet", data_root)
    df = pd.read_parquet(f, columns=columns_only)
    if len(df) == _MISLABELLED_ZEBRA_BLOCKS:
        warnings.warn(
            f"{f} is an old copy with wrong conditions: its windows are split "
            "at frame 53,903 instead of 72,703. Download the corrected table "
            "with unwrap.datasets.ensure_clone(update=True).", stacklevel=2)
    if "Condition" in df.columns:
        df["Condition"] = pd.Categorical(
            df["Condition"],
            categories=["pre-approach", "post-approach"],
            ordered=True,
        )
    return df


def load_zebra_group_escape_raw(
    data_root: Path | None = None,
    *,
    sort: bool = True,
    tracks: list[str] | None = None,
) -> pd.DataFrame:
    """Load the headings of zebras in every video frame.

    This is the source of :func:`load_zebra_group_escape` and much larger: 3,897,536
    frames of 59 tracks from 4 flights.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``zebra_group_escape``. The default is the
        downloaded copy.
    sort : bool
        Put the rows in the order of the original file.
    tracks : list of str, optional
        Load only these tracks, such as ``["observation088-5"]``.

    Returns
    -------
    pandas.DataFrame
        One row per frame of a zebra: ``observation`` (the flight), ``track_number``,
        ``frame``, ``compass_bearing``, ``pre_scare`` (whether the frame is before the
        approach) and ``row_index``, the row in the original file.

    Examples
    --------
    >>> from unwrap.datasets import load_zebra_group_escape_raw
    >>> frames = load_zebra_group_escape_raw()  # doctest: +SKIP
    """
    base = _resolve_dir("zebra_group_escape", data_root)
    raw = base / "raw"
    _require_dir(raw)
    files = (sorted(raw.glob("*.parquet")) if tracks is None
             else [raw / f"{track}.parquet" for track in tracks])
    if not files:
        raise FileNotFoundError(f"no raw zebra files under {raw}")
    df = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    approach = pd.read_csv(base / "scare_frames.csv", encoding="utf-8-sig")
    approach = approach.set_index("observation")["scare_frame"]
    df["pre_scare"] = df["frame"] < df["observation"].map(approach)
    if sort:
        df = df.sort_values("row_index", kind="mergesort").reset_index(drop=True)
    return df


def load_zebra_group_escape_postures(
    data_root: Path | None = None,
    *,
    observation: str = "observation088",
    tracks: list[int] | None = None,
) -> pd.DataFrame:
    """Load the positions of zebras in every video frame.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``zebra_group_escape``. The default is the
        downloaded copy.
    observation : str
        The flight.
    tracks : list of int, optional
        Numbers of the tracks to load. The default is all tracks of the flight.

    Returns
    -------
    pandas.DataFrame
        One row per frame of a zebra: ``frame``, ``track_number`` and the position of its
        center, ``kp0_x`` and ``kp0_y``, in meters (UTM zone 37N). The position is missing
        if the zebra was not detected.

    Raises
    ------
    FileNotFoundError
        If the flight has no such track.

    Examples
    --------
    >>> from unwrap.datasets import load_zebra_group_escape_postures
    >>> positions = load_zebra_group_escape_postures()  # doctest: +SKIP
    """
    base = _resolve_dir("zebra_group_escape", data_root)
    pos = base / "postures"
    _require_dir(pos)
    if tracks is None:
        files = sorted(pos.glob(f"{observation}-*.parquet"))
    else:
        files = [pos / f"{observation}-{int(t)}.parquet" for t in tracks]
    files = [f for f in files if f.exists()]
    if not files:
        raise FileNotFoundError(f"no posture files under {pos} for {observation}")
    return pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)


def load_zebra_group_escape_mosaic(
    data_root: Path | None = None,
    *,
    xlim: tuple[float, float] | None = None,
    ylim: tuple[float, float] | None = None,
    max_side_px: int | None = 4000,
) -> tuple:
    """Load the aerial image under the map of the zebras.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``zebra_group_escape``. The default is the
        downloaded copy.
    xlim, ylim : tuple of float, optional
        The window to load, in meters (UTM zone 37N). The default is the whole image.
    max_side_px : int, optional
        Reduce the image so that its longer side has at most this many pixels. ``None``
        keeps the full resolution of 0.027 m per pixel.

    Returns
    -------
    image : numpy.ndarray
        The image with the colors RGBA, ``(height, width, 4)``.
    extent : tuple of float
        Its left, right, bottom and top edge in meters, for ``ax.imshow``.

    Raises
    ------
    ValueError
        If the window lies outside the image.

    Examples
    --------
    >>> from unwrap.datasets import load_zebra_group_escape_mosaic
    >>> image, extent = load_zebra_group_escape_mosaic()       # doctest: +SKIP
    >>> ax.imshow(image, extent=extent, origin="upper")        # doctest: +SKIP
    """
    import json

    import numpy as np
    from PIL import Image

    base = _resolve_dir("zebra_group_escape", data_root)
    mos = base / "mosaic"
    _require_dir(mos)
    manifest = json.loads((mos / "manifest.json").read_text())
    left, right = manifest["extent"]["left"], manifest["extent"]["right"]
    top, bottom = manifest["extent"]["top"], manifest["extent"]["bottom"]
    ps = manifest["pixel_size_m"]
    n_rows, n_cols = manifest["n_rows"], manifest["n_cols"]

    # global pixel window (row 0 = top = y == top; cols increase with x)
    c0, c1 = 0, n_cols
    if xlim is not None:
        c0 = max(0, int(np.floor((min(xlim) - left) / ps)))
        c1 = min(n_cols, int(np.ceil((max(xlim) - left) / ps)))
    r0, r1 = 0, n_rows
    if ylim is not None:
        r0 = max(0, int(np.floor((top - max(ylim)) / ps)))
        r1 = min(n_rows, int(np.ceil((top - min(ylim)) / ps)))
    if c0 >= c1 or r0 >= r1:
        raise ValueError("requested window lies outside the mosaic crop")

    strips = []
    for tile in manifest["tiles"]:
        t0, t1 = tile["row0"], tile["row0"] + tile["nrows"]
        if t1 <= r0 or t0 >= r1:
            continue
        img = Image.open(mos / tile["file"]).convert("RGBA")
        a = np.asarray(img)
        del img
        if t0 < r0 or t0 + a.shape[0] > r1:  # keep only intersecting rows
            lo, hi = max(r0 - t0, 0), min(r1 - t0, a.shape[0])
            a = a[lo:hi]
        strips.append(a[:, c0:c1])
    out = np.concatenate(strips, axis=0)

    extent = (left + c0 * ps, left + c1 * ps, top - r1 * ps, top - r0 * ps)
    if max_side_px is not None and max(out.shape[:2]) > max_side_px:
        scale = max_side_px / max(out.shape[:2])
        w_new = max(1, int(round(out.shape[1] * scale)))
        h_new = max(1, int(round(out.shape[0] * scale)))
        img = Image.fromarray(out, mode="RGBA")
        out = np.asarray(img.resize((w_new, h_new), Image.NEAREST))
    return out, extent


def _read_bats_excel(filename: str, data_root: Path | None, *,
                     columns_only: list[str] | None) -> pd.DataFrame:
    """Read a bats ``.xls`` (legacy BIFF) from the bats dataset subdir.

    These are the original tracking-export/workbook files, kept verbatim in
    ``unwrap-data``. They are read with the ``calamine`` engine; declare
    ``python-calamine`` (pandas >= 3 uses it by default, and it reads the
    legacy ``.xls`` format that ``xlrd``/``openpyxl`` do not).
    """
    f = _resolve_file("bat_homing", filename, data_root)
    df = pd.read_excel(f, engine="calamine")
    if columns_only is not None:
        df = df[columns_only]
    return df


def load_bat_homing_tracks(
    data_root: Path | None = None,
    *,
    columns_only: list[str] | None = None,
) -> pd.DataFrame:
    """Load the flights of bats after they were moved away from home.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``bat_homing``. The default is the
        downloaded copy.
    columns_only : list of str, optional
        Keep only these columns.

    Returns
    -------
    pandas.DataFrame
        One row per tracked position, 28,350 in total, with the bat (``tag``), the
        ``time``, the position (``x``, ``y``, ``lon``, ``lat``, ``alt``) and other
        measurements of the flight, such as ``distDest``, the distance to the destination.

    See Also
    --------
    load_bat_homing_info : The treatment and other data of each bat.

    Examples
    --------
    >>> from unwrap.datasets import load_bat_homing_tracks
    >>> positions = load_bat_homing_tracks()  # doctest: +SKIP
    """
    return _read_bats_excel("dataAll_trackDest.xls", data_root,
                            columns_only=columns_only)


def load_bat_homing_info(
    data_root: Path | None = None,
    *,
    columns_only: list[str] | None = None,
) -> pd.DataFrame:
    """Load the table of the bats of the homing experiments.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``bat_homing``. The default is the
        downloaded copy.
    columns_only : list of str, optional
        Keep only these columns.

    Returns
    -------
    pandas.DataFrame
        One row per bat, 67 in total, with 56 columns, such as ``tag``, ``year``,
        ``treatment``, ``translocationPoint``, ``flyHome`` and ``flyAgamon``. Join it to
        :func:`load_bat_homing_tracks` by ``tag``.

    Examples
    --------
    >>> from unwrap.datasets import load_bat_homing_info, load_bat_homing_tracks
    >>> tracks = load_bat_homing_tracks()  # doctest: +SKIP
    >>> tracks = tracks.merge(load_bat_homing_info(), on="tag")  # doctest: +SKIP
    """
    return _read_bats_excel("all_bats_info.xls", data_root,
                            columns_only=columns_only)


def load_bat_homing_lake_outline(
    data_root: Path | None = None,
) -> "object":
    """Load the shoreline of the Agamon Hula lake, the destination of some of the bats.

    The outline is © OpenStreetMap contributors and under the Open Database
    License 1.0 (https://www.openstreetmap.org/copyright). The other bat files
    are under CC BY 4.0.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``bat_homing``. The default is the
        downloaded copy.

    Returns
    -------
    geopandas.GeoDataFrame
        One polygon in latitude and longitude (EPSG:4326). It needs ``geopandas``.

    See Also
    --------
    unwrap.targets.direction_field : The direction from a position to the lake.

    Examples
    --------
    >>> from unwrap.datasets import load_bat_homing_lake_outline
    >>> lake = load_bat_homing_lake_outline()  # doctest: +SKIP
    """
    import geopandas as gpd

    f = _resolve_file("bat_homing", "agamon_hula_lake_outline.geojson",
                      data_root)
    return gpd.read_file(f)


def bat_homing_lake_outline_path(
    data_root: Path | None = None,
) -> Path:
    """The file with the shoreline of the Agamon Hula lake.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``bat_homing``. The default is the
        downloaded copy.

    Returns
    -------
    pathlib.Path
        The ``.geojson`` file that :func:`load_bat_homing_lake_outline` reads.

    Examples
    --------
    >>> from unwrap.datasets import bat_homing_lake_outline_path
    >>> path = bat_homing_lake_outline_path()  # doctest: +SKIP
    """
    return _resolve_file(
        "bat_homing", "agamon_hula_lake_outline.geojson", data_root
    )


#: The black bear table and its MD5, copied byte for byte from
#: FabiolaIannarilli/HMs_Activity at commit 1757b82 (CC BY 4.0).
BLACK_BEAR_FILE = "occasions_cbind_Ursus_americanus_seasons.csv"
BLACK_BEAR_MD5 = "640b6059f886cf394e68ecd5e90dc606"


def load_black_bear_activity(
    data_root: Path | None = None,
    *,
    md5: str | None = BLACK_BEAR_MD5,
) -> pd.DataFrame:
    """Load the records of black bears at camera traps in northern Minnesota.

    Parameters
    ----------
    data_root : str or pathlib.Path, optional
        A copy of ``unwrap-data``, or its folder ``bear_activity``. The default is the
        downloaded copy.
    md5 : str, optional
        Expected checksum of the file. ``None`` skips the check.

    Returns
    -------
    pandas.DataFrame
        One row per camera site, hour of the day (``Time``, 0 to 23) and season
        (``Season``, ``"S"`` or ``"F"``), with the number of one-hour occasions with a bear
        (``success``) and without one (``failure``).

    Raises
    ------
    ValueError
        If the file differs from the published one.

    Notes
    -----
    The records are from 100 camera sites in 2016 to 2018. Cite
    `Iannarilli et al. 2025 <https://doi.org/10.1111/1365-2656.14213>`_ and
    `their data <https://doi.org/10.13020/w1x9-3650>`_.

    Examples
    --------
    >>> from unwrap.datasets import load_black_bear_activity
    >>> occasions = load_black_bear_activity()  # doctest: +SKIP
    """
    import hashlib

    f = _resolve_file("bear_activity", BLACK_BEAR_FILE, data_root)
    digest = hashlib.md5(f.read_bytes()).hexdigest()
    if md5 is not None and digest != md5:
        raise ValueError(
            f"black bear table changed: MD5 {digest}, expected {md5}")
    return pd.read_csv(f, index_col=0)


# ---------------------------------------------------------------------------
# Deprecated loader names. Each example has one name, used for its notebook,
# study folder and loader; the former loader names stay as aliases that warn
# and are removed after 1.0.

def _deprecated_alias(new, old_name: str):
    @functools.wraps(new)
    def alias(*args, **kwargs):
        warnings.warn(f"{old_name} is deprecated; use {new.__name__}",
                      DeprecationWarning, stacklevel=2)
        return new(*args, **kwargs)
    alias.__name__ = alias.__qualname__ = old_name
    alias.__doc__ = f"Deprecated name for :func:`{new.__name__}` (removed after 1.0)."
    return alias


load_directional = _deprecated_alias(load_locust_decision, "load_directional")
load_density_order = _deprecated_alias(load_locust_marching, "load_density_order")
load_locust_alignment = _deprecated_alias(load_locust_marching, "load_locust_alignment")
load_beetle_security_light = _deprecated_alias(load_beetle_light_pollution,
                                               "load_beetle_security_light")
load_zebra_bearings = _deprecated_alias(load_zebra_group_escape, "load_zebra_bearings")
load_zebra_bearings_raw = _deprecated_alias(load_zebra_group_escape_raw,
                                            "load_zebra_bearings_raw")
load_zebra_postures = _deprecated_alias(load_zebra_group_escape_postures,
                                        "load_zebra_postures")
load_zebra_mosaic = _deprecated_alias(load_zebra_group_escape_mosaic, "load_zebra_mosaic")
load_bats_tracks = _deprecated_alias(load_bat_homing_tracks, "load_bats_tracks")
load_bats_info = _deprecated_alias(load_bat_homing_info, "load_bats_info")
load_bats_lake_outline = _deprecated_alias(load_bat_homing_lake_outline,
                                           "load_bats_lake_outline")
bats_lake_outline_path = _deprecated_alias(bat_homing_lake_outline_path,
                                           "bats_lake_outline_path")
