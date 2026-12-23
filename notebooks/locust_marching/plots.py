"""Figure helpers for the locust marching notebook.

The post-hoc computations live in ``posthoc`` and the drawing lives here. Each
``plot_*`` function is a single call from the notebook, followed by
``plt.show()``. The code is split by topic, and this module re-exports every
name, so callers keep using ``plots.<name>``:

* ``plot_common``:      the style, the saver, the colour key and the axis style;
* ``trajectory_plots``: the locusts' paths and the drawings of the stimulus;
* ``result_plots``:     the order effects, alignment and predicted headings;
* ``ppc_plots``:        the posterior predictive check figures.

To replace the saver, patch ``_save`` in the module that defines the figure
function, not here.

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
    _EXTRA_RC,
    set_style,
    _save,
    _tight_layout,
    _lerp,
    cell_color,
    _color_key_axes,
    _style_axis,
)
from .trajectory_plots import (
    _sorted_unique,
    nice_ceil,
    kappa_from_order,
    plot_trajectory_grid,
    plot_mean_vector_grid,
    plot_order_density_trajectories,
    plot_order_density_pairwise_trajectories,
)
from .result_plots import (
    plot_alignment,
    plot_polar_pdfs,
    ORDER_EFFECT_STYLE,
    plot_order_effects,
)
from .ppc_plots import (
    PPC_INTERVAL_PROB,
    _rc_params_46_49,
    _HandlerPatchOverLine,
    plot_alignment_ppc_bootstrap,
    plot_cell_ppc_dots,
    plot_individual_ppc,
)
