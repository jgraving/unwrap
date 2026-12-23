"""Post-hoc computations for the locust marching notebook.

Each function computes what one figure or table shows, and the drawing is in
``plots.py``. The code is split by topic, and this module re-exports every
name, so callers keep using ``posthoc.<name>``:

* ``step_table``:            the table of steps and its scaled predictors;
* ``own_direction``:         each locust's own mean direction and concentration;
* ``order_density_effects``: agreement and alignment by order and density;
* ``model_comparison``:      the sampling gates and the leave-one-individual-out
  comparisons;
* ``ppc``:                   the data bootstrap and the posterior predictive
  checks.
"""
# ruff: noqa: F401  (this module re-exports every name it had before the split)
from .step_table import (
    DENS_MIN,
    DENS_MAX,
    normalize,
    log2_scale,
    _make_X,
    _levels,
    fit_table,
    mean_direction_table,
)
from .own_direction import (
    standard_names,
    _agreement_by_animal,
    _own_direction_eta,
    own_directions,
    fitted_animals,
)
from .order_density_effects import (
    _population,
    _offset_nodes,
    new_animal_alignment,
    new_animal_pdf,
    order_effects,
    observed_agreement,
    alignment_stats,
    polar_pdf_stats,
    _linear_hdi_mean,
)
from .model_comparison import (
    GATES,
    ANGLES,
    sampling_gates,
    own_direction_log_lik,
    compare_versions,
    own_direction_loio,
    own_direction_gate,
    own_direction_comparison,
    step_comparison,
)
from .ppc import (
    data_cell_bootstrap,
    model_cell_ppc,
    individual_ppc,
)
