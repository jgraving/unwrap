"""Figure helpers for the zebra group-escape notebook.

The post-hoc computations live in ``posthoc`` and the drawing lives here. Each
``plot_*`` function is a single call from the notebook. The code is split by
topic, and this module re-exports every name, so callers keep using
``plots.<name>``:

* ``plot_common``:  the style, the palette, the axis helpers and the saver;
* ``map_plots``:    the escape-response maps;
* ``design_plots``: the causal diagram and the speed time series;
* ``ppc_plots``:    the posterior predictive check figure;
* ``result_plots``: the model comparison, response and decomposition figures.

To replace the saver, patch ``_save`` in the module that defines the figure
function, not here.

Figures render at display resolution (100 dpi) in the notebook and are saved
as 300 dpi vector files under ``<repo>/figures/zebra/`` (gitignored). Every
public figure function accepts a ``save`` flag (on by default) and an explicit
repo-relative ``save_path``.
"""
# ruff: noqa: F401  (this module re-exports every name it ever had)
from pathlib import Path

import warnings

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import ArrowStyle, FancyArrowPatch
from matplotlib.transforms import offset_copy

from unwrap import plots as _plots

from .posthoc import (
    alignment_response,
    group_summary_stats,
    observed_alignment_bins,
)

from .plot_common import (  # noqa: E402
    FIG_DIR,
    TICK_LEN,
    TICK_W,
    AX_LW,
    FONT_SZ,
    _EXTRA_RC,
    set_style,
    _CB,
    PRE_COLOR,
    POST_COLOR,
    PRE_MARK,
    POST_MARK,
    MARKER_SHRINK,
    SCALE_S,
    S_GROUP_POLAR,
    S_EMP_POLAR,
    LEGEND_MS,
    _save,
    _tight_layout,
    _restore_ticks,
    _despine,
    ESTIMATE_COLOR,
    OBS_COLOR,
    MODEL_LABELS,
    _shades,
)
from .map_plots import (  # noqa: E402
    _save_map,
    frames_every_distance_greedy,
    _decimate_points,
    add_scale_bar_dual,
    add_compass,
    draw_escape_map,
    plot_escape_map,
    _finish_escape_map,
    save_escape_map_family,
)
from .design_plots import (  # noqa: E402
    _dag_icon,
    draw_dag,
    draw_time_series,
    plot_time_series,
)
from .ppc_plots import (  # noqa: E402
    _track_flight,
    _track_sort_key,
    zebra_label,
    plot_ppc,
)
from .result_plots import (  # noqa: E402
    plot_loo_comparison,
    plot_alignment_response,
    plot_group_summary,
    plot_group_summary_by_flight,
    plot_speed_alignment,
    DECOMPOSITION_ROWS,
    NEGATIVE_COLOR,
    MEDIATOR_ALPHA,
    DECOMPOSITION_LABELS,
    draw_decomposition,
    draw_relative_density_ring,
    plot_approach_decomposition,
    plot_kappa_effects,
    plot_density_curves_supplement,
    JOINT_PREDICTORS,
    plot_joint_density_curves,
)
