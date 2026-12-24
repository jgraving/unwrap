"""Post-hoc computations for the zebra group-escape notebook.

Each function computes everything one figure or table shows; the drawing is in
``plots.py``. The code is split by topic, and this module re-exports every name,
so callers keep using ``posthoc.<name>``:

* ``step_terms``:       building blocks shared by the modules below;
* ``directions``:       mean directions and concentrations per zebra;
* ``model_comparison``: the convergence gate and the leave-one-out tables;
* ``response_curves``:  the response against alignment, speed and distance;
* ``joint_density``:    the density for pairs of predictors;
* ``ppc``:              the posterior predictive checks;
* ``decomposition``:    the direct and mediated parts of the approach response.
"""
# ruff: noqa: F401  (this module re-exports every name it ever had)
import numpy as np
import pandas as pd
import pymc as pm
from scipy.stats import circmean


# The models (formulas, priors, sampling settings and fit-cache codes) are
# defined in models.py; they are re-exported here for the post-hoc code and
# for callers that read them as ``posthoc.MODELS`` etc.
from .models import (  # noqa: F401
    ALL_MODELS, CACHE_CODES, KAPPA_LINK, KAPPA_TERMS, MODEL_SAMPLING, MODEL_TERMS,
    MODEL_VARIANTS, MODELS, build_model, model_priors, speed_sq_of,
)

from .step_terms import (  # noqa: E402
    SUMMARY_HDI_PROB,
    SPEED_NODES,
    neighbor_speed_to_z,
    distance_to_z,
    SWEPT_PREDICTORS,
    speed_to_z,
    DENSITY_HALF_WIDTH,
)
from .directions import (  # noqa: E402
    posterior_directions,
    summary_stats,
)
from .model_comparison import (  # noqa: E402
    loo_comparison,
    fit_gate,
    group_loo_comparison,
    group_loo_steps,
    gate_table,
    pareto_k_table,
)
from .response_curves import (  # noqa: E402
    alignment_response,
    speed_density_curves,
    predictor_density_curves,
    speed_alignment_response,
    resultant_length_table,
    observed_alignment_bins,
    observed_alignment_bins_boot,
    approach_effects,
    group_summary_stats,
    relative_heading_densities,
    relative_densities_over_range,
    individual_density_curves,
)
from .joint_density import (  # noqa: E402
    joint_density_grid,
    joint_density_peaks,
)
from .ppc import (  # noqa: E402
    ppc_stats,
    ppc_individual_alignment,
    ppc_direction_stats,
)
from .decomposition import (  # noqa: E402
    DECOMPOSITION_FACTORS,
    approach_decomposition,
    direct_effect_summary,
)
