"""Labels of observations (treatment, individual, bin, ...) into groups of rows."""
import numpy as np
import pandas as pd

__all__ = ["label_groups"]


def label_groups(by, n):
    """``[(labels, rows), ...]``, one entry per combination of the labels.

    ``by`` is one label per observation (an array or Series), or several (a
    DataFrame or a dict of columns). ``labels`` is a dict of the combination
    and ``rows`` the positions of its observations, in the sorted order of the
    labels. Without ``by`` all ``n`` observations are one group.
    """
    if by is None:
        return [({}, np.arange(n))]
    if isinstance(by, pd.DataFrame):
        columns = by.reset_index(drop=True)
    elif isinstance(by, dict):
        columns = pd.DataFrame({name: np.asarray(values) for name, values in by.items()})
    else:
        name = getattr(by, "name", None)
        columns = pd.DataFrame({"group" if name is None else name: pd.Series(by).reset_index(drop=True)})
    if len(columns) != n:
        raise ValueError(f"by has {len(columns)} labels for {n} observations: it needs one label "
                         "per observation")
    grouped = columns.groupby(list(columns), observed=True, sort=True)
    code = grouped.ngroup().to_numpy()
    labels = grouped.size().index.to_frame(index=False).to_dict("records")
    return [(cell, np.flatnonzero(code == g)) for g, cell in enumerate(labels)]
