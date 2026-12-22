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

from unwrap.inference import graph_free_rvs, graph_response_params
from unwrap.link import softplus as _softplus
from unwrap.circular import (
    A_of_kappa as _A_of_kappa,
    bootstrap_track_condition as _bootstrap_track_condition,
    circ_mean as _circ_mean,
    circ_mod as _circ_mod,
    circular_mean as _circ_mean_centered,
    hierarchical_bootstrap_group as _hierarchical_bootstrap_group,
    linear_hdi as _linear_hdi,
    resultant_length_angles as _resultant_length,
    sorted_groups as _sorted_tracks,
    stack_posterior_1d as _stack_1d,
    vonmises_logpdf,
    vonmises_pdf,
    wrap_0_2pi as _wrap_0_2pi,
)

# The models (formulas, priors, sampling settings and fit-cache codes) are
# defined in models.py; they are re-exported here for the post-hoc code and
# for callers that read them as ``posthoc.MODELS`` etc.
from .models import (  # noqa: F401
    ALL_MODELS, CACHE_CODES, KAPPA_LINK, KAPPA_TERMS, MODEL_SAMPLING, MODEL_TERMS,
    MODEL_VARIANTS, MODELS, _kappa_of, build_model, model_priors, speed_sq_of,
)

from .step_terms import (  # noqa: E402
    SUMMARY_HDI_PROB,
    PPC_HDI_PROB,
    _as_samples,
    _circ_hdi_centered,
    _alignment_to_z,
    _n_draws,
    _term_track_slopes,
    _adjust_eta,
    SPEED_NODES,
    _speed_terms,
    _step_kappa_eta,
    _draws,
    _flight_kappa_terms,
    neighbor_speed_to_z,
    distance_to_z,
    SWEPT_PREDICTORS,
    _speed_override,
    speed_to_z,
    DENSITY_HALF_WIDTH,
    _window_density,
    _track_draws,
    _track_kappa_slopes,
    _level_draws,
    _observation_terms,
    _circmean_rows,
)
from .directions import (  # noqa: E402
    posterior_directions,
    summary_stats,
)
from .model_comparison import (  # noqa: E402
    elpd_by_track,
    loo_comparison,
    _STEP_ANGLES,
    fit_gate,
    _has_group_offset,
    _fixed_parts,
    loio_comparison,
    loio_steps,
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
    _RANGE_PREDICTORS,
    relative_densities_over_range,
    individual_density_curves,
)
from .joint_density import (  # noqa: E402
    joint_density_curves,
    _kde_space,
    joint_density_grid,
    joint_density_peaks,
)
from .ppc import (  # noqa: E402
    ppc_bootstrap_stats,
    _simulate_rel_heading,
    ppc_stats,
    ppc_individual_alignment,
    ppc_direction_stats,
)
from .decomposition import (  # noqa: E402
    DECOMPOSITION_FACTORS,
    approach_decomposition,
    direct_effect_summary,
)
