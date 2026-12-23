"""Figure helpers for the locust decision notebook.

The post-hoc computations live in ``posthoc`` and the drawing lives here. Each
``plot_*`` function is a single call from the notebook. The code is split by
topic, and this module re-exports every name, so callers keep using
``plots.<name>``:

* ``plot_common``:  the style, the colours, the saver and the axis helpers;
* ``result_plots``: the paths, the model comparison and the hypothesis tests;
* ``ppc_plots``:    the population density and posterior predictive checks.

To replace the saver or the type size, patch ``_save`` or ``FONT_SZ`` in the
module that uses it, not here.

Figures render at display resolution (100 dpi) in the notebook and are saved
as 300 dpi vector files under ``<repo>/figures/locust/`` (gitignored). Every
public figure function accepts a ``save`` flag (on by default) and an explicit
repo-relative ``save_path``.
"""
# ruff: noqa: F401  (this module re-exports every name it had before the split)
from .plot_common import (
    FIG_DIR,
    FONT_SZ,
    AX_LW,
    TICK_W,
    LINE_W,
    BIMODAL,
    UNIMODAL,
    OBSERVED,
    MODEL_RED,
    _EXTRA_RC,
    DEGREE_TICKS,
    set_style,
    _save,
    _despine,
    _density_legend_handler,
)
from .result_plots import (
    ROW_GAP,
    Y_OFF,
    _asym_xerr,
    _indiv_figure,
    _panel_a_frame,
    _panel_b_p_gt,
    _horizontal_dots,
    plot_trajectories,
    plot_loo_elpd,
    plot_elpd_by_individual,
    plot_hypothesis_density,
    plot_hypothesis_density_polar,
    plot_hypothesis_elpd,
    plot_alignment,
    plot_hypothesis_individual,
    plot_hypothesis_elpd_individual,
    _swarm_offsets,
    plot_hypothesis_density_swarm,
    plot_alignment_individual,
)
from .ppc_plots import (
    plot_directional_validation_cartesian,
    plot_directional_validation_polar,
    plot_individual_ppc_grid,
    plot_predictive_both_models_population,
    plot_predictive_models_polar,
    plot_predictive_both_models_individual,
)
