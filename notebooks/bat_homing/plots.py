"""Figure helpers for the echolocating-bat homing notebook.

The notebook keeps the statistics in ``posthoc.py``; each ``plot_*``
function takes the fit results and the modeling table, computes any
remaining curve quantities through ``posthoc`` where needed, and is a
single call from the notebook, followed by ``plt.show()``. The code lives
in topic modules, and this module re-exports every name, so
``plots.<name>`` works as before:

* :mod:`.plot_common`: style, saving, colours, map constants and map
  furniture (tiles, scale bar, compass, lake outline);
* :mod:`.treatment_plots`: per-treatment coefficients, densities and
  PSIS-LOO deltas;
* :mod:`.ppc_plots`: posterior predictive checks and mixture densities;
* :mod:`.curve_plots`: directedness curves, alignment and per-individual
  summaries.

Style and saving follow the shared house convention from
``unwrap.plots``: figures render at display resolution (100 dpi) in the
notebook cell and are saved as 300 dpi vector files under
``<repo>/figures/bats/``. Every public figure function accepts a
``save`` flag (on by default) and an explicit repo-relative
``save_path`` (the notebook always passes it); the written files are
gitignored.
"""
# ruff: noqa: F401  (this module re-exports every name it ever had)
from pathlib import Path

import os
import warnings
from contextlib import contextmanager

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from shapely.geometry import Polygon, MultiPolygon
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy
from matplotlib.patches import (
    ArrowStyle,
    Circle,
    FancyArrowPatch,
    Patch,
    Rectangle,
)
from matplotlib.ticker import FuncFormatter
import seaborn as sns
import arviz as az

from unwrap import plots as _plots
from unwrap.datasets import bat_homing_lake_outline_path

from .posthoc import (
    KAPPA_UNIFORM,
    circular_modulo,
    sigmoid,
    softplus,
    _stack_samples_first,
    hdi_1d,
    hdi_along_samples,
    _format_treatment_name,
    _title_first_alpha,
    log_i0_stable,
    log_vonmises_pdf,
    build_res_treat_from_vonmises_idata,
    summarize_band,
    format_polar,
    format_treatment_title,
)

from .plot_common import (  # noqa: E402
    FIG_DIR,
    _EXTRA_RC,
    set_style,
    _save,
    _cartodb_quiet,
    _carto_auth,
    EVIDENCE_LABEL,
    LAKE_GEOJSON,
    LAKE_FILL,
    LAKE_EDGE,
    LAKE_LEGEND_LABEL,
    ROOST_LAT,
    ROOST_LON,
    TRANS_POINTS,
    DPI,
    LINE_LW,
    N_COLS,
    EDGE_RADIUS,
    AMP,
    OUTER_LW,
    add_scale_bar_dual,
    add_compass,
    _compact_destination_legend,
    lake_outer_polygon_largest,
)
from .treatment_plots import (  # noqa: E402
    plot_treatment_coefficients_mu_kappa,
    plot_treatment_pred_density_at0_mu_kappa,
    plot_delta_total_and_by_treatment,
    plot_delta_subplots_by_treatment,
    plot_mean_hdi_horizontal,
    plot_mean_hdi_horizontal_on_ax,
)
from .ppc_plots import (  # noqa: E402
    plot_ppc_by_treatment,
    plot_individual_ppc_grid,
    _polar_format_mix,
    _vonmises_pdf_mix,
    plot_mixture_polar_pdfs,
)
from .curve_plots import (  # noqa: E402
    plot_population_curve_smooth,
    plot_population_curve_smooth_compact,
    plot_tag_curves_faceted_4panel,
    _treatment_plot_df,
    _dots_median_interval,
    plot_alignment,
    plot_individual_summaries,
)
