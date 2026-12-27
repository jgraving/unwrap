"""Data loading and preprocessing for the beetle light-pollution notebook
(notebooks/beetle_light_pollution/beetle_light_pollution.ipynb).

The study fits von Mises hierarchy models to beetle heading angles from the
2019 security-light experiment. The raw per-trial table lives in the
``jgraving/unwrap-data`` repository; :func:`load_model_table` pulls
it via :func:`unwrap.datasets.load_beetle_light_pollution` (first use
shallow-clones the data repo to ``~/.cache/unwrap-data``) and applies the
notebook's original transforms: a binary light indicator, a
degrees-to-radians conversion of ``Heading``, wrapping to $(-\\pi, \\pi]$
via :func:`unwrap.link.numpy.circular_modulo`, and the column rename /
categorisation the models expect.
"""

import numpy as np
import pandas as pd

from unwrap.circular import circular_mean, resultant_length
from unwrap.datasets import load_beetle_light_pollution
from unwrap.link.numpy import circular_modulo


def load_model_table(data_root=None):
    """Load the security-light trials and build the modelling table.

    ``data_root`` optionally selects an existing unwrap-data directory, avoiding
    any download (used by the reproducible publication-figure command).

    Returns
    -------
    pandas.DataFrame
        Columns ``Light`` (0/1), ``Individual`` (category of ``Beetle``
        labels), ``Trial``, ``HeadingRadians`` (in $(-\\pi, \\pi]$); rows
        with non-numeric or missing headings are dropped. Bit-identical to
        the notebook's former inline data cell.
    """
    df = load_beetle_light_pollution(data_root=data_root)

    # Create a binary indicator for the Light (1 for 'ON', 0 for 'OFF')
    df['Light'] = df['Experiment'].apply(lambda x: 1 if 'ON' in x else 0)

    # Convert the 'Heading' column from degrees to radians
    df['Heading'] = pd.to_numeric(df['Heading'], errors='coerce')  # Convert non-numeric values (e.g., 'NA') to NaN
    df['HeadingRadians'] = np.deg2rad(df['Heading'])

    # Normalize the heading radians to be between -pi and pi
    df['HeadingRadians'] = df['HeadingRadians'].apply(lambda x: circular_modulo(x) if pd.notnull(x) else x)

    # Keep only the relevant columns and drop rows with missing values
    df = df[['Light', 'Beetle', 'Trial', 'HeadingRadians']].dropna().copy()
    df.reset_index(drop=True, inplace=True)

    # Rename columns: change 'Beetle' to 'Individual'
    df = df.rename(columns={'Beetle': 'Individual'})
    df['Individual'] = df['Individual'].astype('category')

    return df


def observed_table(df):
    """The observed bearings of each lighting condition, one row each: the
    number of bearings and beetles, the mean direction of the beetles in
    degrees, and the mean resultant lengths within individuals (lowest, median
    and highest beetle) and between the beetles' mean directions."""
    rows = {}
    for light, name in ((0, "light off"), (1, "light on")):
        bearings = [g.to_numpy() for _, g in
                    df[df["Light"] == light].groupby("Individual", observed=True)["HeadingRadians"]]
        within = np.array([float(resultant_length(b)) for b in bearings])
        means = np.array([float(circular_mean(b)) for b in bearings])
        rows[name] = {"bearings": sum(map(len, bearings)), "beetles": len(bearings),
                      "within individuals: lowest": within.min(),
                      "within individuals: median": np.median(within),
                      "within individuals: highest": within.max(),
                      "between individuals": float(resultant_length(means)),
                      "mean direction (°)": np.rad2deg(float(circular_mean(means))) % 360}
    return pd.DataFrame.from_dict(rows, orient="index").rename_axis("condition")
