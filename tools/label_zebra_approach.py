# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy", "pandas", "pyarrow"]
# ///
"""Label the zebra bearings in jgraving/unwrap-data before or after the approach.

Each flight has its own approach frame in ``zebra_group_escape/scare_frames.csv``.
The first release of the data used the frame of observation053 (53,903) for
every flight. This script writes the labels from the frames in the file:

- ``raw/<track>.parquet``: ``pre_scare`` is true for the frames before the
  flight's approach frame. Every other column is kept as it is.
- ``zebra_bearings_blocks.parquet``: the circular mean bearing of every
  complete window of 300 frames, per track of observation088 and condition,
  recomputed from the raw files.

Running it again changes nothing. Usage::

    uv run tools/label_zebra_approach.py .../unwrap-data/zebra_group_escape
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

#: The flight in the block table.
BLOCK_OBSERVATION = "observation088"
#: Frames per window (10 s at 30 Hz).
BLOCK_FRAMES = 300


def approach_frames(folder: Path) -> dict[str, int]:
    """``{observation: approach frame}`` from ``scare_frames.csv``."""
    table = pd.read_csv(folder / "scare_frames.csv", encoding="utf-8-sig")
    return dict(zip(table["observation"], table["scare_frame"].astype(int)))


def label_raw_file(path: Path, approach: dict[str, int]) -> int:
    """Write the correct ``pre_scare`` to one raw file, if any label is wrong.
    Returns the number of labels changed."""
    table = pq.read_table(path)
    (observation,) = table["observation"].unique().to_pylist()
    before = table["frame"].to_numpy() < approach[observation]
    changed = int((table["pre_scare"].to_numpy() != before).sum())
    if changed:
        column = table.schema.get_field_index("pre_scare")
        labelled = table.set_column(column, table.schema.field(column), pa.array(before))
        pq.write_table(labelled, path)
        if not pq.read_table(path).equals(labelled, check_metadata=True):
            raise ValueError(f"{path} does not read back as it was written")
    return changed


def block_means(track: pd.DataFrame, approach_frame: int) -> pd.DataFrame:
    """Circular mean bearings (radians) of one track's complete windows, with
    the windows counted from the first frame of each condition."""
    track = track.sort_values("row_index", kind="mergesort")
    bearing = np.deg2rad(track["compass_bearing"].to_numpy())
    after = track["frame"].to_numpy() >= approach_frame
    parts = []
    for flag, condition in enumerate(("pre-approach", "post-approach")):
        values = bearing[after == bool(flag)]
        n = len(values) // BLOCK_FRAMES
        windows = values[:n * BLOCK_FRAMES].reshape(n, BLOCK_FRAMES)
        parts.append(pd.DataFrame({
            "Track": track["track_number"].iat[0],
            "Observation": track["observation"].iat[0],
            "Condition": condition,
            "HeadingRadians": np.arctan2(np.sin(windows).mean(axis=1),
                                         np.cos(windows).mean(axis=1)),
            "PostStimulus": flag}))
    return pd.concat(parts, ignore_index=True)


def block_table(folder: Path, approach_frame: int) -> pd.DataFrame:
    """The block table of :data:`BLOCK_OBSERVATION`, in track-name order."""
    files = sorted((folder / "raw").glob(f"{BLOCK_OBSERVATION}-*.parquet"),
                   key=lambda path: path.stem)
    return pd.concat([block_means(pd.read_parquet(path), approach_frame)
                      for path in files], ignore_index=True)


def same_blocks(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    """Whether two block tables agree. Bearings may differ by rounding, which
    depends on the platform's sine and cosine."""
    labels = ["Track", "Observation", "Condition", "PostStimulus"]
    return (len(a) == len(b)
            and all((a[c].to_numpy() == b[c].to_numpy()).all() for c in labels)
            and np.allclose(a["HeadingRadians"], b["HeadingRadians"], rtol=0, atol=1e-12))


def main(argv=None):
    """Label the files of one ``zebra_group_escape`` folder."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path, help="the zebra_group_escape folder of unwrap-data")
    folder = parser.parse_args(argv).folder
    approach = approach_frames(folder)
    changed = {path.stem: label_raw_file(path, approach)
               for path in sorted((folder / "raw").glob("*.parquet"))}
    print(f"{sum(changed.values()):,} labels changed in "
          f"{sum(n > 0 for n in changed.values())} of {len(changed)} raw files")
    blocks = block_table(folder, approach[BLOCK_OBSERVATION])
    path = folder / "zebra_bearings_blocks.parquet"
    if not same_blocks(blocks, pd.read_parquet(path)):
        schema = pq.read_schema(path).remove_metadata()
        pq.write_table(pa.Table.from_pandas(blocks, preserve_index=False)
                       .cast(schema), path)
        print(f"{path.name}: {len(blocks):,} windows written")


if __name__ == "__main__":
    main()
