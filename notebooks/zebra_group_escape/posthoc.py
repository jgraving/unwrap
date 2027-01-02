"""Post-hoc computations for the fits of :mod:`models` and the predictive checks.

Each function computes everything one figure or table shows; the drawing is in
``plots.py``. The code is split by topic, and this module re-exports every name,
so callers keep using ``posthoc.<name>``:

* ``step_terms``:       building blocks shared by the modules below;
* ``directions``:       mean directions and concentrations per zebra;
* ``model_comparison``: the convergence gate and the leave-one-out tables;
* ``ppc``:              the posterior predictive checks;
* ``decomposition``:    the direct and mediated parts of the approach response.

The results of the consensus fits are in ``consensus_results``.
"""
# ruff: noqa: F401  (this module re-exports every name it ever had)
import numpy as np
import pandas as pd
import pymc as pm
from scipy.stats import circmean


from .step_terms import (  # noqa: E402
    SUMMARY_HDI_PROB,
    SPEED_NODES,
    neighbor_speed_to_z,
    distance_to_z,
    SWEPT_PREDICTORS,
    speed_to_z,
)
from .model_comparison import (  # noqa: E402
    loo_comparison,
    fit_gate,
    group_loo_comparison,
    group_loo_steps,
    gate_table,
    population_table,
    pareto_k_table,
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
